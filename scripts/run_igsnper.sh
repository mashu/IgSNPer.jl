#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${ROOT_DIR}"

usage() {
  cat <<'EOF'
Usage:
  scripts/run_igsnper.sh FASTA OUTPUT_TSV [--coordinates FILE] [--aggtsv FILE] [--run-dir DIR] [extra IgSNPer args...]

Description:
  Downloads required GRCh37/GRCh38 reference files if missing, ensures indexing, and runs IgSNPer.

Examples:
  scripts/run_igsnper.sh IGHV.fasta result.tsv
  scripts/run_igsnper.sh KI+1KGP-IGHV-SHORT.fasta out.tsv --aggtsv evidence.tsv --run-dir run_ki
  scripts/run_igsnper.sh sample.fasta out.tsv --coordinates data/coordinates-long.tsv -- --significance-mode weighted
EOF
}

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" || $# -lt 2 ]]; then
  usage
  exit 0
fi

FASTA="$1"
OUTPUT="$2"
shift 2

COORDINATES="data/coordinates.tsv"
AGGTSV=""
RUN_DIR="run"
EXTRA_ARGS=()

while [[ $# -gt 0 ]]; do
  case "$1" in
    --coordinates)
      COORDINATES="$2"
      shift 2
      ;;
    --aggtsv)
      AGGTSV="$2"
      shift 2
      ;;
    --run-dir)
      RUN_DIR="$2"
      shift 2
      ;;
    --)
      shift
      EXTRA_ARGS=("$@")
      break
      ;;
    *)
      EXTRA_ARGS+=("$1")
      shift
      ;;
  esac
done

if [[ ! -f "${FASTA}" ]]; then
  echo "Input FASTA not found: ${FASTA}" >&2
  exit 1
fi

if [[ ! -f "${COORDINATES}" ]]; then
  echo "Coordinates TSV not found: ${COORDINATES}" >&2
  exit 1
fi

if [[ ! -f "mapping.json" ]]; then
  echo "mapping.json not found in repository root." >&2
  exit 1
fi

mkdir -p data

download_if_missing() {
  local url="$1"
  local target="$2"
  if [[ -f "${target}" ]]; then
    echo "[ok] ${target} exists"
    return
  fi
  echo "[download] ${target}"
  wget -O "${target}" "${url}"
}

ensure_faidx() {
  local fasta_gz="$1"
  if [[ ! -f "${fasta_gz}" ]]; then
    echo "Missing FASTA file: ${fasta_gz}" >&2
    exit 1
  fi
  if [[ ! -f "${fasta_gz}.fai" ]]; then
    echo "[index] samtools faidx ${fasta_gz}"
    samtools faidx "${fasta_gz}"
  else
    echo "[ok] ${fasta_gz}.fai exists"
  fi
}

ensure_vcf_index() {
  local vcf_gz="$1"
  if [[ ! -f "${vcf_gz}" ]]; then
    echo "Missing VCF file: ${vcf_gz}" >&2
    exit 1
  fi
  if [[ ! -f "${vcf_gz}.csi" ]]; then
    echo "[index] bcftools index ${vcf_gz}"
    bcftools index "${vcf_gz}"
  else
    echo "[ok] ${vcf_gz}.csi exists"
  fi
}

download_if_missing "ftp://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.25_GRCh37.p13/GCF_000001405.25_GRCh37.p13_genomic.fna.gz" "data/GCF_000001405.25_GRCh37.p13_genomic.fna.gz"
download_if_missing "ftp://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.fna.gz" "data/GCF_000001405.40_GRCh38.p14_genomic.fna.gz"
download_if_missing "https://ftp.ncbi.nih.gov/snp/latest_release/VCF/GCF_000001405.25.gz" "data/GCF_000001405.25.gz"
download_if_missing "https://ftp.ncbi.nih.gov/snp/latest_release/VCF/GCF_000001405.40.gz" "data/GCF_000001405.40.gz"

ensure_faidx "data/GCF_000001405.25_GRCh37.p13_genomic.fna.gz"
ensure_faidx "data/GCF_000001405.40_GRCh38.p14_genomic.fna.gz"
ensure_vcf_index "data/GCF_000001405.25.gz"
ensure_vcf_index "data/GCF_000001405.40.gz"

CMD=(julia --project=. scripts/start_igsnper.jl "${FASTA}" "${COORDINATES}" "${OUTPUT}" --json mapping.json --run-dir "${RUN_DIR}")
if [[ -n "${AGGTSV}" ]]; then
  CMD+=(--aggtsv "${AGGTSV}")
fi
if [[ ${#EXTRA_ARGS[@]} -gt 0 ]]; then
  CMD+=("${EXTRA_ARGS[@]}")
fi

echo "[run] ${CMD[*]}"
"${CMD[@]}"
