#!/bin/bash
set -euo pipefail

GUPPY_OUT_DIR="${1:-guppy_out}"
OUTPUT_FASTQ="${2:-combined_pass.fastq.gz}"

PASS_DIR="${GUPPY_OUT_DIR}/pass"
if [[ ! -d "${PASS_DIR}" ]]; then
    echo "Error: pass directory not found: ${PASS_DIR}" >&2
    exit 1
fi

mapfile -t PASS_FILES < <(find "${PASS_DIR}" -type f \( -name "*.fastq.gz" -o -name "*.fq.gz" \) | sort)
if (( ${#PASS_FILES[@]} == 0 )); then
    echo "Error: no pass FASTQ files (*.fastq.gz or *.fq.gz) found in ${PASS_DIR}" >&2
    exit 1
fi

mkdir -p "$(dirname "${OUTPUT_FASTQ}")"
printf '%s\0' "${PASS_FILES[@]}" | xargs -0 cat > "${OUTPUT_FASTQ}"

echo "Combined ${#PASS_FILES[@]} files into: ${OUTPUT_FASTQ}"
