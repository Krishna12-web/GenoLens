#!/usr/bin/env bash
# FASTQ to annotated VCF using nf-core/sarek (alignment, GATK HaplotypeCaller, SnpEff).
#
#   ./run_pipeline.sh test                       small built-in test run, checks your setup
#   ./run_pipeline.sh run <fastq_folder>         real run, writes results/ and for_app/
#   WES=1 TARGETS=targets.bed ./run_pipeline.sh run <fastq_folder>      exome run
#
# Needs Linux, macOS or WSL2 with Java 17+, Nextflow and Docker. A human whole genome needs
# a large machine (plan for 32+ GB RAM, several hundred GB disk and many hours). Exomes are far lighter.
set -euo pipefail

SAREK_VERSION="3.12.0"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MODE="${1:-}"

need() { command -v "$1" >/dev/null 2>&1 || { echo "Missing requirement: $1. $2" >&2; exit 1; }; }
need java "Install Java 17 or newer."
need nextflow "See https://www.nextflow.io/docs/latest/install.html"
need docker "Install Docker and make sure the daemon is running."
NF_MIN="25.10.4"   # required by nf-core/sarek 3.12.0
NF_VER="$(nextflow -version 2>/dev/null | grep -oE 'version [0-9]+(\.[0-9]+)+' | head -n1 | awk '{print $2}')"
if [ -z "$NF_VER" ] || [ "$(printf '%s\n%s\n' "$NF_MIN" "$NF_VER" | sort -V | head -n1)" != "$NF_MIN" ]; then
  echo "nf-core/sarek $SAREK_VERSION needs Nextflow $NF_MIN or newer (found: ${NF_VER:-unknown}). Run: nextflow self-update" >&2
  exit 1
fi
docker info >/dev/null 2>&1 || { echo "Docker is installed but not running." >&2; exit 1; }

case "$MODE" in
  test)
    nextflow run nf-core/sarek -r "$SAREK_VERSION" -profile test,docker --outdir "$HERE/results_test"
    echo "Test run finished. Results are in $HERE/results_test"
    ;;
  run)
    FASTQ_DIR="${2:?Give the folder that holds your FASTQ files}"
    need python3 "Install Python 3."
    python3 "$HERE/make_samplesheet.py" "$FASTQ_DIR" "$HERE/samplesheet.csv"
    EXTRA=()
    if [ "${WES:-0}" = "1" ]; then
      EXTRA+=(--wes)
      if [ -n "${TARGETS:-}" ]; then
        EXTRA+=(--intervals "$TARGETS")
      fi
    fi
    nextflow run nf-core/sarek -r "$SAREK_VERSION" -profile docker -resume \
      --input "$HERE/samplesheet.csv" --outdir "$HERE/results" \
      --genome GATK.GRCh38 --tools haplotypecaller,snpeff --download_cache --outdir_cache "$HERE/annotation_cache" \
      ${EXTRA[@]+"${EXTRA[@]}"}
    mkdir -p "$HERE/for_app"
    find "$HERE/results/annotation" -name "*_snpEff.ann.vcf.gz" -exec cp {} "$HERE/for_app/" \;
    if [ -z "$(ls -A "$HERE/for_app")" ]; then
      echo "The run finished but no annotated VCF was found under $HERE/results/annotation." >&2
      exit 1
    fi
    echo "Done. Upload the files in $HERE/for_app to the Variant scoring tab."
    ;;
  *)
    sed -n '2,9p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
    exit 1
    ;;
esac
