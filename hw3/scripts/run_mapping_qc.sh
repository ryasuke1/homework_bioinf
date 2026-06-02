#!/usr/bin/env bash
set -euo pipefail

SAMPLE="SRR826450"
READ1_URL="https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR826/SRR826450/SRR826450_1.fastq.gz"
READ2_URL="https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR826/SRR826450/SRR826450_2.fastq.gz"
REFERENCE_URL="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2/GCF_000005845.2_ASM584v2_genomic.fna.gz"
WORKDIR="."
THREADS="4"
THRESHOLD="90"
SKIP_FASTQC="0"
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(cd -- "$SCRIPT_DIR/.." && pwd)"

usage() {
  cat <<'USAGE'
Usage: scripts/run_mapping_qc.sh [options]

Runs the E. coli paired-end mapping quality algorithm:
download reads/reference -> FastQC -> bwa index -> bwa mem -> SAM/BAM/sort/index
-> samtools flagstat -> mapped-read percent parser -> OK/not OK.

Options:
  --sample NAME          Sample/accession name [SRR826450]
  --read1-url URL        R1 FASTQ(.gz) URL
  --read2-url URL        R2 FASTQ(.gz) URL
  --reference-url URL    Reference FASTA(.gz) URL
  --workdir DIR          Output root [current directory]
  --threads N            Threads for bwa/samtools/FastQC [4]
  --threshold PERCENT    OK threshold for mapped reads [90]
  --skip-fastqc          Skip FastQC step
  -h, --help             Show this help
USAGE
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --sample) SAMPLE="$2"; shift 2 ;;
    --read1-url) READ1_URL="$2"; shift 2 ;;
    --read2-url) READ2_URL="$2"; shift 2 ;;
    --reference-url) REFERENCE_URL="$2"; shift 2 ;;
    --workdir) WORKDIR="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --threshold) THRESHOLD="$2"; shift 2 ;;
    --skip-fastqc) SKIP_FASTQC="1"; shift ;;
    -h|--help) usage; exit 0 ;;
    *) echo "Unknown option: $1" >&2; usage >&2; exit 1 ;;
  esac
done

require_cmd() {
  if ! command -v "$1" >/dev/null 2>&1; then
    echo "Required command not found: $1" >&2
    exit 1
  fi
}

download_if_missing() {
  local url="$1"
  local output="$2"
  if [[ -s "$output" ]]; then
    echo "[skip] $output already exists"
    return
  fi
  echo "[download] $url -> $output"
  curl -L --fail --retry 3 --output "$output" "$url"
}

require_cmd curl
require_cmd gzip
require_cmd bwa
require_cmd samtools
require_cmd python3
if [[ "$SKIP_FASTQC" != "1" ]]; then
  require_cmd fastqc
fi

RAW_DIR="$WORKDIR/data/raw"
REF_DIR="$WORKDIR/data/reference"
ALIGN_DIR="$WORKDIR/data/alignment"
FASTQC_DIR="$WORKDIR/data/fastqc"
RESULTS_DIR="$WORKDIR/results"
mkdir -p "$RAW_DIR" "$REF_DIR" "$ALIGN_DIR" "$FASTQC_DIR" "$RESULTS_DIR"

READ1="$RAW_DIR/${SAMPLE}_1.fastq.gz"
READ2="$RAW_DIR/${SAMPLE}_2.fastq.gz"
REFERENCE_GZ="$REF_DIR/GCF_000005845.2_ASM584v2_genomic.fna.gz"
REFERENCE="$REF_DIR/GCF_000005845.2_ASM584v2_genomic.fna"
SAM="$ALIGN_DIR/${SAMPLE}.sam"
BAM="$ALIGN_DIR/${SAMPLE}.bam"
SORTED_BAM="$ALIGN_DIR/${SAMPLE}.sorted.bam"
FLAGSTAT="$RESULTS_DIR/${SAMPLE}.flagstat.txt"
QC_TSV="$RESULTS_DIR/${SAMPLE}.mapping_qc.tsv"
QC_TEXT="$RESULTS_DIR/${SAMPLE}.mapping_qc.txt"

echo "[input] sample=$SAMPLE"
echo "[input] read1=$READ1_URL"
echo "[input] read2=$READ2_URL"
echo "[input] reference=$REFERENCE_URL"

download_if_missing "$READ1_URL" "$READ1"
download_if_missing "$READ2_URL" "$READ2"
download_if_missing "$REFERENCE_URL" "$REFERENCE_GZ"

if [[ ! -s "$REFERENCE" ]]; then
  echo "[reference] decompress $REFERENCE_GZ"
  gzip -dc "$REFERENCE_GZ" > "$REFERENCE"
else
  echo "[skip] $REFERENCE already exists"
fi

if [[ "$SKIP_FASTQC" != "1" ]]; then
  echo "[fastqc] $READ1 $READ2"
  fastqc -t "$THREADS" -o "$FASTQC_DIR" "$READ1" "$READ2"
fi

if [[ ! -s "${REFERENCE}.bwt" ]]; then
  echo "[bwa index] $REFERENCE"
  bwa index "$REFERENCE"
else
  echo "[skip] bwa index already exists"
fi

echo "[bwa mem] create $SAM"
bwa mem -t "$THREADS" "$REFERENCE" "$READ1" "$READ2" > "$SAM"

echo "[samtools view] SAM -> BAM"
samtools view -@ "$THREADS" -bS "$SAM" > "$BAM"

echo "[samtools sort] $BAM -> $SORTED_BAM"
samtools sort -@ "$THREADS" -o "$SORTED_BAM" "$BAM"

echo "[samtools index] $SORTED_BAM"
samtools index "$SORTED_BAM"

echo "[samtools flagstat] $SORTED_BAM -> $FLAGSTAT"
samtools flagstat "$SORTED_BAM" > "$FLAGSTAT"

echo "[parse flagstat] threshold=${THRESHOLD}%"
python3 "$PROJECT_DIR/scripts/parse_flagstat.py" "$FLAGSTAT" --threshold "$THRESHOLD" --format tsv --output "$QC_TSV"
python3 "$PROJECT_DIR/scripts/parse_flagstat.py" "$FLAGSTAT" --threshold "$THRESHOLD" --format text --output "$QC_TEXT"

echo "[result]"
cat "$QC_TEXT"
