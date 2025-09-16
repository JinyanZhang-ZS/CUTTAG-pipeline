#!/usr/bin/env bash
set -euo pipefail

# ================================
# User-configurable parameters
# ================================
BAM_DIR="2.bam"                 # Directory containing BAM files
META="sample_meta.txt"          # Sample metadata (5 columns: bam group protein peak_type rep)
OUT_DIR="5.peaks"               # Output directory for peak files

# Peak calling parameters
GENOME_SIZE="mm"                # Genome size: "hs" for human, "mm" for mouse, or numeric (e.g. 2.7e9)
FORMAT="BAMPE"                  # BAMPE for paired-end; BAM for single-end
BROAD_CUTOFF=0.05               # Broad peak cutoff (common: 0.1 or 0.05)
QVAL=0.01                       # q-value for narrow peaks
THREADS=8

mkdir -p "${OUT_DIR}"

# Detect delimiter (tab or comma)
DELIM=$'\t'
if head -1 "${META}" | grep -q ','; then DELIM=','; fi

# Check MACS2
command -v macs2 >/dev/null 2>&1 || { echo "ERROR: macs2 not found in PATH"; exit 1; }

# Read metadata line by line: 5 columns (bam group protein peak_type rep)
while IFS="${DELIM}" read -r bam_name group protein peak_type rep || [[ -n "${bam_name:-}" ]]; do
  [[ -z "${bam_name:-}" ]] && continue

  # Normalize BAM path
  bam="${bam_name}"
  [[ "${bam}" != *.bam ]] && bam="${bam}.bam"
  bam_path="${BAM_DIR}/${bam}"
  [[ -f "${bam_path}" ]] || { echo "ERROR: BAM not found: ${bam_path}"; exit 1; }

  # Normalize replicate tag
  rep_tag="${rep}"
  [[ "${rep_tag}" =~ ^[0-9]+$ ]] && rep_tag="rep${rep_tag}"

  # Output prefix
  name="${group}_${protein}_${rep_tag}"

  # Peak type
  pt=$(echo "${peak_type}" | tr '[:upper:]' '[:lower:]')
  case "${pt}" in
    broad|b|br)
      echo ">> ${name}: calling peaks in BROAD mode (cutoff=${BROAD_CUTOFF})"
      macs2 callpeak \
        -t "${bam_path}" \
        -n "${name}" \
        -g "${GENOME_SIZE}" \
        -f "${FORMAT}" \
        --broad --broad-cutoff "${BROAD_CUTOFF}" \
        --keep-dup all \
        --outdir "${OUT_DIR}"
      ;;
    narrow|n|na)
      echo ">> ${name}: calling peaks in NARROW mode (q=${QVAL})"
      macs2 callpeak \
        -t "${bam_path}" \
        -n "${name}" \
        -g "${GENOME_SIZE}" \
        -f "${FORMAT}" \
        -q "${QVAL}" \
        --keep-dup all \
        --outdir "${OUT_DIR}"
      ;;
    *)
      echo "ERROR: Column 4 (peak_type) must be 'broad' or 'narrow' (got: ${peak_type}, sample: ${name})"
      exit 1
      ;;
  esac
done < "${META}"

echo "✅ Peak calling finished. Results saved in: ${OUT_DIR}/"
echo "  Broad peaks : ${OUT_DIR}/*_peaks.broadPeak"
echo "  Narrow peaks: ${OUT_DIR}/*_peaks.narrowPeak"