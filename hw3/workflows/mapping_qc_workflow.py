from __future__ import annotations

import gzip
import re
import shutil
import subprocess
from pathlib import Path
from typing import NamedTuple

from flytekit import task, workflow


DEFAULT_SAMPLE = "SRR826450"
DEFAULT_READ1_URL = (
    "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR826/SRR826450/SRR826450_1.fastq.gz"
)
DEFAULT_READ2_URL = (
    "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR826/SRR826450/SRR826450_2.fastq.gz"
)
DEFAULT_REFERENCE_URL = (
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/"
    "GCF_000005845.2_ASM584v2/GCF_000005845.2_ASM584v2_genomic.fna.gz"
)


class FastqPair(NamedTuple):
    read1_path: str
    read2_path: str


class BamOutputs(NamedTuple):
    bam_path: str
    sorted_bam_path: str
    bai_path: str


class QCSummary(NamedTuple):
    flagstat_path: str
    summary_path: str
    mapped_percent: float
    status: str


def _run(command: list[str], stdout_path: str | None = None) -> None:
    if stdout_path is None:
        subprocess.run(command, check=True)
        return

    with open(stdout_path, "wb") as stdout:
        subprocess.run(command, check=True, stdout=stdout)


def _download(url: str, output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    if output.exists() and output.stat().st_size > 0:
        return
    _run(["curl", "-L", "--fail", "--retry", "3", "--output", str(output), url])


@task
def download_reference(reference_url: str, out_dir: str) -> str:
    ref_dir = Path(out_dir) / "data" / "reference"
    gz_path = ref_dir / "GCF_000005845.2_ASM584v2_genomic.fna.gz"
    fasta_path = ref_dir / "GCF_000005845.2_ASM584v2_genomic.fna"

    _download(reference_url, gz_path)
    if not fasta_path.exists() or fasta_path.stat().st_size == 0:
        with gzip.open(gz_path, "rb") as source, open(fasta_path, "wb") as target:
            shutil.copyfileobj(source, target)
    return str(fasta_path)


@task
def download_fastq_pair(sample: str, read1_url: str, read2_url: str, out_dir: str) -> FastqPair:
    raw_dir = Path(out_dir) / "data" / "raw"
    read1_path = raw_dir / f"{sample}_1.fastq.gz"
    read2_path = raw_dir / f"{sample}_2.fastq.gz"

    _download(read1_url, read1_path)
    _download(read2_url, read2_path)
    return FastqPair(str(read1_path), str(read2_path))


@task
def index_reference(reference_path: str) -> str:
    if not Path(f"{reference_path}.bwt").exists():
        _run(["bwa", "index", reference_path])
    return reference_path


@task
def run_fastqc(read1_path: str, read2_path: str, out_dir: str, threads: int) -> str:
    fastqc_dir = Path(out_dir) / "data" / "fastqc"
    fastqc_dir.mkdir(parents=True, exist_ok=True)
    _run(["fastqc", "-t", str(threads), "-o", str(fastqc_dir), read1_path, read2_path])
    return str(fastqc_dir)


@task
def align_reads(
    sample: str,
    indexed_reference_path: str,
    read1_path: str,
    read2_path: str,
    fastqc_dir: str,
    out_dir: str,
    threads: int,
) -> str:
    Path(fastqc_dir).mkdir(parents=True, exist_ok=True)
    sam_path = Path(out_dir) / "data" / "alignment" / f"{sample}.flyte.sam"
    sam_path.parent.mkdir(parents=True, exist_ok=True)
    _run(
        [
            "bwa",
            "mem",
            "-t",
            str(threads),
            indexed_reference_path,
            read1_path,
            read2_path,
        ],
        stdout_path=str(sam_path),
    )
    return str(sam_path)


@task
def sam_to_sorted_bam(sample: str, sam_path: str, out_dir: str, threads: int) -> BamOutputs:
    alignment_dir = Path(out_dir) / "data" / "alignment"
    bam_path = alignment_dir / f"{sample}.flyte.bam"
    sorted_bam_path = alignment_dir / f"{sample}.flyte.sorted.bam"
    bai_path = Path(f"{sorted_bam_path}.bai")

    _run(["samtools", "view", "-@", str(threads), "-bS", sam_path], stdout_path=str(bam_path))
    _run(["samtools", "sort", "-@", str(threads), "-o", str(sorted_bam_path), str(bam_path)])
    _run(["samtools", "index", str(sorted_bam_path)])
    return BamOutputs(str(bam_path), str(sorted_bam_path), str(bai_path))


@task
def run_flagstat(sample: str, sorted_bam_path: str, out_dir: str) -> str:
    results_dir = Path(out_dir) / "results"
    results_dir.mkdir(parents=True, exist_ok=True)
    flagstat_path = results_dir / f"{sample}.flyte.flagstat.txt"
    _run(["samtools", "flagstat", sorted_bam_path], stdout_path=str(flagstat_path))
    return str(flagstat_path)


@task
def parse_mapping_qc(sample: str, flagstat_path: str, threshold: float, out_dir: str) -> QCSummary:
    mapped_re = re.compile(r"^(\d+)\s+\+\s+(\d+)\s+mapped\s+\(([0-9.]+)%\s*:")
    total_re = re.compile(r"^(\d+)\s+\+\s+(\d+)\s+in total")
    total_reads = 0
    mapped_reads = 0
    mapped_percent = -1.0

    for line in Path(flagstat_path).read_text(encoding="utf-8").splitlines():
        if total_match := total_re.match(line):
            total_reads = int(total_match.group(1)) + int(total_match.group(2))
        if mapped_match := mapped_re.match(line):
            mapped_reads = int(mapped_match.group(1)) + int(mapped_match.group(2))
            mapped_percent = float(mapped_match.group(3))
            break

    if mapped_percent < 0:
        raise ValueError(f"Could not parse mapped percent from {flagstat_path}")

    status = "OK" if mapped_percent >= threshold else "not OK"
    summary = (
        "sample\ttotal_reads\tmapped_reads\tmapped_percent\tthreshold_percent\tstatus\n"
        f"{sample}\t{total_reads}\t{mapped_reads}\t{mapped_percent:.2f}\t{threshold:.2f}\t{status}\n"
    )
    summary_path = Path(out_dir) / "results" / f"{sample}.flyte.mapping_qc.tsv"
    summary_path.write_text(summary, encoding="utf-8")
    return QCSummary(flagstat_path, str(summary_path), mapped_percent, status)


@workflow
def mapping_quality_workflow(
    sample: str = DEFAULT_SAMPLE,
    reference_url: str = DEFAULT_REFERENCE_URL,
    read1_url: str = DEFAULT_READ1_URL,
    read2_url: str = DEFAULT_READ2_URL,
    out_dir: str = ".",
    threads: int = 4,
    threshold: float = 90.0,
) -> QCSummary:
    reference = download_reference(reference_url=reference_url, out_dir=out_dir)
    fastqs = download_fastq_pair(
        sample=sample,
        read1_url=read1_url,
        read2_url=read2_url,
        out_dir=out_dir,
    )
    indexed_reference = index_reference(reference_path=reference)
    fastqc_dir = run_fastqc(
        read1_path=fastqs.read1_path,
        read2_path=fastqs.read2_path,
        out_dir=out_dir,
        threads=threads,
    )
    sam_path = align_reads(
        sample=sample,
        indexed_reference_path=indexed_reference,
        read1_path=fastqs.read1_path,
        read2_path=fastqs.read2_path,
        fastqc_dir=fastqc_dir,
        out_dir=out_dir,
        threads=threads,
    )
    bam_outputs = sam_to_sorted_bam(
        sample=sample,
        sam_path=sam_path,
        out_dir=out_dir,
        threads=threads,
    )
    flagstat_path = run_flagstat(
        sample=sample,
        sorted_bam_path=bam_outputs.sorted_bam_path,
        out_dir=out_dir,
    )
    return parse_mapping_qc(
        sample=sample,
        flagstat_path=flagstat_path,
        threshold=threshold,
        out_dir=out_dir,
    )
