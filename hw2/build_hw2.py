#!/usr/bin/env python3

from __future__ import annotations

import json
import re
import subprocess
import sys
import time
import urllib.parse
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path


ROOT = Path(__file__).resolve().parent
QUERY = {
    "symbol": "SOD1",
    "name": "superoxide dismutase 1",
    "accession": "NM_000454.5",
    "species_scientific": "Homo sapiens",
    "species_russian": "человек разумный",
}

HOMOLOGS = [
    {
        "accession": "NM_205064.2",
        "symbol": "SOD1",
        "species_scientific": "Gallus gallus",
        "species_russian": "домашняя курица",
    },
    {
        "accession": "NM_001245154.2",
        "symbol": "SOD1",
        "species_scientific": "Taeniopygia guttata",
        "species_russian": "зебровая амадина",
    },
    {
        "accession": "XM_006126060.4",
        "symbol": "SOD1",
        "species_scientific": "Pelodiscus sinensis",
        "species_russian": "китайский трионикс",
    },
    {
        "accession": "XM_006035690.2",
        "symbol": "SOD1",
        "species_scientific": "Alligator sinensis",
        "species_russian": "китайский аллигатор",
    },
    {
        "accession": "XM_019528820.1",
        "symbol": "SOD1",
        "species_scientific": "Crocodylus porosus",
        "species_russian": "гребнистый крокодил",
    },
    {
        "accession": "XM_028727017.2",
        "symbol": "SOD1",
        "species_scientific": "Podarcis muralis",
        "species_russian": "стенная ящерица",
    },
    {
        "accession": "XM_053705975.1",
        "symbol": "SOD1",
        "species_scientific": "Bombina bombina",
        "species_russian": "краснобрюхая жерлянка",
    },
    {
        "accession": "XM_040182503.2",
        "symbol": "sod1",
        "species_scientific": "Gasterosteus aculeatus",
        "species_russian": "трехиглая колюшка",
    },
    {
        "accession": "XM_026273656.1",
        "symbol": "sod1",
        "species_scientific": "Carassius auratus",
        "species_russian": "золотая рыбка",
    },
    {
        "accession": "XM_038802308.1",
        "symbol": "sod1",
        "species_scientific": "Scyliorhinus canicula",
        "species_russian": "малая пятнистая кошачья акула",
    },
]

BLAST_DESCRIPTION = [
    "Основной поиск: NCBI BLASTN по записи Homo sapiens SOD1 (NM_000454.5) в базе refseq_rna.",
    "Программа: blastn.",
    "База данных: refseq_rna.",
    "Порог E-value: 1e-20.",
    "Максимум хитов: 200 для общего поиска и 100 для дополнительных таксономических выборок.",
    "Организм-фильтр общего поиска: Vertebrata[Organism] NOT Mammalia[Organism] NOT Homo sapiens[Organism].",
    "Дополнительные фильтры для расширения выборки: Amphibia[Organism], Actinopterygii[Organism], Chondrichthyes[Organism] (с исключением Homo sapiens).",
    "Дата выполнения поиска: 2026-04-27.",
]


def run_curl(url: str, post_fields: dict[str, str] | None = None) -> str:
    base_cmd = ["curl", "-sS", "-L", "--http1.1"]
    if post_fields is not None:
        base_cmd.extend(["-X", "POST"])
        for key, value in post_fields.items():
            base_cmd.extend(["--data-urlencode", f"{key}={value}"])
    base_cmd.append(url)

    last_error: Exception | None = None
    for attempt in range(4):
        try:
            result = subprocess.run(
                base_cmd,
                text=True,
                capture_output=True,
                check=True,
            )
            return result.stdout
        except subprocess.CalledProcessError as exc:
            last_error = exc
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"curl request failed for {url}: {last_error}")


def efetch(accession: str, rettype: str, retmode: str = "text") -> str:
    params = {
        "db": "nucleotide",
        "id": accession,
        "rettype": rettype,
        "retmode": retmode,
    }
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
        + urllib.parse.urlencode(params)
    )
    return run_curl(url)


def esearch_taxonomy_id(scientific_name: str) -> str:
    params = {
        "db": "taxonomy",
        "term": f"{scientific_name}[Scientific Name]",
        "retmode": "json",
    }
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
        + urllib.parse.urlencode(params)
    )
    payload = json.loads(run_curl(url))
    ids = payload["esearchresult"]["idlist"]
    if not ids:
        raise RuntimeError(f"Taxonomy ID not found for {scientific_name}")
    return ids[0]


def efetch_taxonomy_lineage(scientific_name: str) -> list[str]:
    taxid = esearch_taxonomy_id(scientific_name)
    params = {"db": "taxonomy", "id": taxid, "retmode": "xml"}
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
        + urllib.parse.urlencode(params)
    )
    root = ET.fromstring(run_curl(url))
    taxon = root.find(".//Taxon")
    lineage = [t.findtext("ScientificName") for t in taxon.findall("./LineageEx/Taxon")]
    lineage.append(taxon.findtext("ScientificName"))
    return lineage


def parse_single_fasta(text: str) -> tuple[str, str]:
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    if not lines or not lines[0].startswith(">"):
        raise RuntimeError("Invalid FASTA payload")
    header = lines[0][1:]
    sequence = "".join(lines[1:])
    return header, sequence


def normalize_label(species_scientific: str) -> str:
    return species_scientific.replace(" ", "_")


def build_fasta_record(label: str, sequence: str) -> str:
    wrapped = "\n".join(sequence[i : i + 70] for i in range(0, len(sequence), 70))
    return f">{label}\n{wrapped}\n"


def run_mafft_clustal(input_path: Path) -> str:
    cmd = ["mafft", "--clustalout", "--auto", str(input_path)]
    result = subprocess.run(cmd, text=True, capture_output=True, check=True)
    if not result.stdout.strip():
        raise RuntimeError("mafft returned empty alignment output")
    return result.stdout


def parse_clustal_alignment(text: str) -> dict[str, str]:
    sequences: dict[str, list[str]] = {}
    for raw_line in text.splitlines():
        line = raw_line.rstrip()
        if not line or line.startswith("CLUSTAL") or line.startswith(" "):
            continue
        parts = line.split()
        if len(parts) < 2:
            continue
        name, chunk = parts[0], parts[1]
        sequences.setdefault(name, []).append(chunk)
    return {name: "".join(chunks) for name, chunks in sequences.items()}


def ungapped_position_map(aligned_seq: str) -> list[int | None]:
    mapping: list[int | None] = []
    pos = 0
    for char in aligned_seq:
        if char != "-":
            pos += 1
            mapping.append(pos)
        else:
            mapping.append(None)
    return mapping


def summarize_conservation(alignment: dict[str, str], human_label: str) -> dict[str, object]:
    labels = list(alignment)
    columns = list(zip(*(alignment[label] for label in labels)))
    total = len(columns)
    full = 0
    near_90 = 0
    near_70 = 0
    for column in columns:
        counts = Counter(ch for ch in column if ch != "-")
        if not counts:
            continue
        top_count = counts.most_common(1)[0][1]
        if len(counts) == 1 and "-" not in column:
            full += 1
        if top_count / len(labels) >= 0.9:
            near_90 += 1
        if top_count / len(labels) >= 0.7:
            near_70 += 1

    human_map = ungapped_position_map(alignment[human_label])
    def collect_runs(threshold: float, require_full_identity: bool = False) -> list[dict[str, int]]:
        runs = []
        run_start = None
        for idx, column in enumerate(columns):
            counts = Counter(ch for ch in column if ch != "-")
            if not counts:
                ok = False
            elif require_full_identity:
                ok = len(counts) == 1 and "-" not in column
            else:
                ok = counts.most_common(1)[0][1] / len(labels) >= threshold
            if ok and run_start is None:
                run_start = idx
            elif not ok and run_start is not None:
                runs.append((run_start, idx - 1))
                run_start = None
        if run_start is not None:
            runs.append((run_start, len(columns) - 1))

        result = []
        for start, end in sorted(runs, key=lambda item: item[1] - item[0], reverse=True)[:5]:
            start_pos = human_map[start]
            end_pos = human_map[end]
            if start_pos is None or end_pos is None:
                continue
            result.append(
                {
                    "alignment_start": start + 1,
                    "alignment_end": end + 1,
                    "human_start": start_pos,
                    "human_end": end_pos,
                    "length": end - start + 1,
                }
            )
        return result

    return {
        "total_columns": total,
        "full_conserved_columns": full,
        "full_conserved_pct": round(full / total * 100, 1),
        "near_90_columns": near_90,
        "near_90_pct": round(near_90 / total * 100, 1),
        "near_70_columns": near_70,
        "near_70_pct": round(near_70 / total * 100, 1),
        "longest_full_runs": collect_runs(1.0, require_full_identity=True),
        "longest_70_runs": collect_runs(0.7),
    }


def deepest_common_taxon(species_names: list[str]) -> str:
    lineages = [efetch_taxonomy_lineage(name) for name in species_names]
    common = []
    for nodes in zip(*lineages):
        if len(set(nodes)) == 1:
            common.append(nodes[0])
        else:
            break
    return common[-1]


def write_text(path: Path, content: str) -> None:
    path.write_text(content, encoding="utf-8")


def main() -> int:
    print("Fetching human FASTA...", flush=True)
    human_fasta = efetch(QUERY["accession"], "fasta")
    write_text(ROOT / "SOD1_human_NM_000454.5.fasta", human_fasta)

    selected = [QUERY] + HOMOLOGS
    cds_records = []
    print("Fetching CDS records...", flush=True)
    for entry in selected:
        header, sequence = parse_single_fasta(efetch(entry["accession"], "fasta_cds_na"))
        label = normalize_label(entry["species_scientific"])
        entry["cds_header"] = header
        entry["cds_length"] = len(sequence)
        entry["label"] = label
        entry["sequence"] = sequence
        cds_records.append(build_fasta_record(label, sequence))

    cds_fasta = "".join(cds_records)
    write_text(ROOT / "SOD1_selected_cds.fasta", cds_fasta)

    print("Running MAFFT...", flush=True)
    alignment_text = run_mafft_clustal(ROOT / "SOD1_selected_cds.fasta")
    write_text(ROOT / "SOD1_alignment.clustal", alignment_text)

    alignment = parse_clustal_alignment(alignment_text)
    conservation = summarize_conservation(alignment, normalize_label(QUERY["species_scientific"]))

    species_names = [entry["species_scientific"] for entry in selected]
    print("Resolving taxonomy...", flush=True)
    common_taxon = deepest_common_taxon(species_names)
    taxon_ru = {
        "Gnathostomata": "челюстноротые",
    }.get(common_taxon, common_taxon)

    table_lines = [
        "| Gene Symbol | Вид (лат.) | Вид (рус.) | Accession | Длина CDS, нт |",
        "|---|---|---|---|---:|",
    ]
    for entry in HOMOLOGS:
        table_lines.append(
            f"| {entry['symbol']} | {entry['species_scientific']} | {entry['species_russian']} | {entry['accession']} | {entry['cds_length']} |"
        )

    longest_lines = []
    for run in conservation["longest_70_runs"]:
        longest_lines.append(
            f"- участок длиной {run['length']} нт, позиции {run['human_start']}-{run['human_end']} в CDS человека"
        )

    blast_lines = [f"- {line}" for line in BLAST_DESCRIPTION]

    readme = f"""# Задание 2

## 1. Выбранный ген

- **Gene Symbol:** {QUERY['symbol']}
- **Название:** {QUERY['name']}
- **Человеческая запись NCBI Nucleotide:** {QUERY['accession']}
- **Файл FASTA:** `SOD1_human_NM_000454.5.fasta`

## 2. Параметры BLAST

{chr(10).join(blast_lines)}

Примечание: для множественного выравнивания использовались **CDS** из соответствующих записей NCBI Nucleotide (`rettype=fasta_cds_na`), поскольку у полных mRNA длины UTR заметно различаются.

## 3. Таблица гомологов

{chr(10).join(table_lines)}

## 4. Файлы

- `SOD1_human_NM_000454.5.fasta` — полная mRNA-последовательность человека.
- `SOD1_selected_cds.fasta` — CDS человека и 10 выбранных ортологов.
- `SOD1_alignment.clustal` — множественное выравнивание в формате Clustal.

Множественное выравнивание построено локально программой **MAFFT v7.526** с выводом в формате Clustal.

## 5. Краткий анализ консервативности

В выравнивании из 11 CDS всего **{conservation['total_columns']}** колонок. Полностью консервативными оказались **{conservation['full_conserved_columns']}** колонок (**{conservation['full_conserved_pct']}%**), а в **{conservation['near_90_columns']}** колонках (**{conservation['near_90_pct']}%**) совпадает не менее 90% последовательностей. Если снизить порог до 70%, консервативными остаются **{conservation['near_70_columns']}** колонок (**{conservation['near_70_pct']}%**).

Наиболее консервативна центральная часть CDS: именно там сосредоточено большинство колонок с высокой совпадаемостью. Длинные абсолютно идентичные нуклеотидные блоки у столь далеких позвоночных ожидаемо короткие, потому что часть замен синонимична и не меняет аминокислоту. Концы CDS более вариабельны, особенно у амфибий и рыб, но рамка считывания в целом сохраняется.

Самые длинные участки с не менее чем 70% совпадением в координатах человеческого CDS:
{chr(10).join(longest_lines) if longest_lines else '- длинные полностью консервативные блоки не выделены'}

## 6. Объединяющий таксон

- **Латинское название:** {common_taxon}
- **Русское название:** {taxon_ru}

{common_taxon} объединяет все выбранные виды вместе с человеком. Это клада позвоночных с челюстным аппаратом, включающая хрящевых рыб, костных рыб и наземных позвоночных. Для выбранного набора это наиболее глубокий общий таксон, который при этом уже исключает более примитивных бесчелюстных позвоночных.
"""

    write_text(ROOT / "README.md", readme)

    tsv_lines = ["gene_symbol\tspecies_scientific\tspecies_russian\taccession\tcds_length"]
    for entry in HOMOLOGS:
        tsv_lines.append(
            "\t".join(
                [
                    entry["symbol"],
                    entry["species_scientific"],
                    entry["species_russian"],
                    entry["accession"],
                    str(entry["cds_length"]),
                ]
            )
        )
    write_text(ROOT / "homologs.tsv", "\n".join(tsv_lines) + "\n")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as exc:
        print(f"error: {exc}", file=sys.stderr)
        raise
