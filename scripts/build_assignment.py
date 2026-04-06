#!/usr/bin/env python3

from __future__ import annotations

import csv
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
FASTA_DIR = ROOT / "fasta"
ALIGNMENTS_DIR = ROOT / "alignments"
RESULTS_DIR = ROOT / "results"

NCBI_EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
EBI_REST = "https://www.ebi.ac.uk/Tools/services/rest"
EMAIL = "student@example.com"

GENE_PAIRS = [
    {
        "pair_id": "TYR_Tyr",
        "human_gene": "TYR",
        "human_species": "Homo sapiens",
        "human_accession": "NM_000372",
        "mouse_gene": "Tyr",
        "mouse_species": "Mus musculus",
        "mouse_accession": "NM_011661",
    },
    {
        "pair_id": "OCA2_Oca2",
        "human_gene": "OCA2",
        "human_species": "Homo sapiens",
        "human_accession": "NM_000275",
        "mouse_gene": "Oca2",
        "mouse_species": "Mus musculus",
        "mouse_accession": "NM_021879",
    },
]

TOOLS = {
    "needle": "emboss_needle",
    "water": "emboss_water",
}


def fetch_text(url: str, data: bytes | None = None, method: str | None = None) -> str:
    request = urllib.request.Request(url, data=data, method=method)
    for attempt in range(5):
        try:
            with urllib.request.urlopen(request, timeout=120) as response:
                return response.read().decode("utf-8")
        except urllib.error.HTTPError as exc:
            if exc.code in {429, 500, 502, 503, 504} and attempt < 4:
                time.sleep(2 + attempt)
                continue
            raise
        except urllib.error.URLError:
            if attempt < 4:
                time.sleep(2 + attempt)
                continue
            raise
    raise RuntimeError(f"Failed to fetch URL after retries: {url}")


def fetch_cds_fasta(accession: str) -> tuple[str, str, str]:
    params = urllib.parse.urlencode(
        {
            "db": "nucleotide",
            "id": accession,
            "rettype": "fasta_cds_na",
            "retmode": "text",
        }
    )
    text = fetch_text(f"{NCBI_EUTILS}/efetch.fcgi?{params}")
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    header = lines[0]
    sequence = "".join(lines[1:])
    match = re.search(r"\|([A-Z]{2}_[0-9]+\.[0-9]+)_cds_", header)
    if not match:
        raise ValueError(f"Could not parse accession version from header: {header}")
    accession_version = match.group(1)
    return header, sequence, accession_version


def write_fasta(path: Path, header: str, sequence: str) -> None:
    wrapped = "\n".join(sequence[i : i + 70] for i in range(0, len(sequence), 70))
    path.write_text(f"{header}\n{wrapped}\n", encoding="utf-8")


def submit_alignment(tool_slug: str, sequence_a: str, sequence_b: str) -> str:
    payload = urllib.parse.urlencode(
        {
            "email": EMAIL,
            "stype": "dna",
            "format": "pair",
            "asequence": sequence_a,
            "bsequence": sequence_b,
        }
    ).encode("utf-8")
    return fetch_text(f"{EBI_REST}/{tool_slug}/run", data=payload, method="POST").strip()


def wait_for_job(tool_slug: str, job_id: str) -> None:
    for _ in range(120):
        status = fetch_text(f"{EBI_REST}/{tool_slug}/status/{job_id}").strip()
        if status == "FINISHED":
            return
        if status in {"ERROR", "FAILURE", "NOT_FOUND"}:
            raise RuntimeError(f"{tool_slug} job {job_id} ended with status {status}")
        time.sleep(5)
    raise TimeoutError(f"{tool_slug} job {job_id} did not finish in time")


def fetch_alignment(tool_slug: str, job_id: str) -> str:
    return fetch_text(f"{EBI_REST}/{tool_slug}/result/{job_id}/aln")


def parse_metrics(alignment_text: str) -> dict[str, str | int | float]:
    def required(pattern: str) -> re.Match[str]:
        match = re.search(pattern, alignment_text, flags=re.MULTILINE)
        if not match:
            raise ValueError(f"Pattern not found in alignment output: {pattern}")
        return match

    length = int(required(r"^# Length:\s+(\d+)").group(1))
    identity_match = required(r"^# Identity:\s+(\d+)/(\d+)\s+\(\s*([\d.]+)%\)")
    similarity_match = required(r"^# Similarity:\s+(\d+)/(\d+)\s+\(\s*([\d.]+)%\)")
    gaps_match = required(r"^# Gaps:\s+(\d+)/(\d+)\s+\(\s*([\d.]+)%\)")
    score = float(required(r"^# Score:\s+([-\d.]+)").group(1))
    return {
        "alignment_length": length,
        "identity_n": int(identity_match.group(1)),
        "identity_denom": int(identity_match.group(2)),
        "identity_pct": float(identity_match.group(3)),
        "similarity_n": int(similarity_match.group(1)),
        "similarity_denom": int(similarity_match.group(2)),
        "similarity_pct": float(similarity_match.group(3)),
        "gaps_n": int(gaps_match.group(1)),
        "gaps_denom": int(gaps_match.group(2)),
        "gaps_pct": float(gaps_match.group(3)),
        "score": score,
    }


def build() -> None:
    FASTA_DIR.mkdir(exist_ok=True)
    (ALIGNMENTS_DIR / "needle").mkdir(parents=True, exist_ok=True)
    (ALIGNMENTS_DIR / "water").mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(exist_ok=True)

    rows: list[dict[str, str | int | float]] = []

    for pair in GENE_PAIRS:
        human_header, human_sequence, human_accver = fetch_cds_fasta(pair["human_accession"])
        time.sleep(0.4)
        mouse_header, mouse_sequence, mouse_accver = fetch_cds_fasta(pair["mouse_accession"])
        time.sleep(0.4)

        human_fasta_path = FASTA_DIR / f"{pair['human_gene']}_{human_accver}_cds.fasta"
        mouse_fasta_path = FASTA_DIR / f"{pair['mouse_gene']}_{mouse_accver}_cds.fasta"
        write_fasta(human_fasta_path, human_header, human_sequence)
        write_fasta(mouse_fasta_path, mouse_header, mouse_sequence)

        for tool_name, tool_slug in TOOLS.items():
            job_id = submit_alignment(tool_slug, human_sequence, mouse_sequence)
            wait_for_job(tool_slug, job_id)
            alignment_text = fetch_alignment(tool_slug, job_id)

            alignment_path = ALIGNMENTS_DIR / tool_name / f"{pair['pair_id']}_{tool_name}.txt"
            alignment_path.write_text(alignment_text, encoding="utf-8")

            metrics = parse_metrics(alignment_text)
            longer_length = max(len(human_sequence), len(mouse_sequence))
            metrics["coverage_pct_longer_seq"] = round(
                metrics["alignment_length"] / longer_length * 100, 2
            )
            metrics["tool"] = tool_name
            metrics["pair_id"] = pair["pair_id"]
            metrics["human_gene"] = pair["human_gene"]
            metrics["mouse_gene"] = pair["mouse_gene"]
            metrics["human_accession_version"] = human_accver
            metrics["mouse_accession_version"] = mouse_accver
            metrics["human_cds_length"] = len(human_sequence)
            metrics["mouse_cds_length"] = len(mouse_sequence)
            metrics["job_id"] = job_id
            rows.append(metrics)
            time.sleep(1)

    fieldnames = [
        "pair_id",
        "tool",
        "human_gene",
        "mouse_gene",
        "human_accession_version",
        "mouse_accession_version",
        "human_cds_length",
        "mouse_cds_length",
        "alignment_length",
        "coverage_pct_longer_seq",
        "identity_n",
        "identity_denom",
        "identity_pct",
        "similarity_n",
        "similarity_denom",
        "similarity_pct",
        "gaps_n",
        "gaps_denom",
        "gaps_pct",
        "score",
        "job_id",
    ]

    with (RESULTS_DIR / "alignment_metrics.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    try:
        build()
    except Exception as exc:
        print(f"build failed: {exc}", file=sys.stderr)
        raise
