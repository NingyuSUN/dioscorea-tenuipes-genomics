#!/bin/bash
set -euo pipefail

# ============================================================
# 19_novoplasty_mitochondria.sh
# Run NOVOPlasty for mitochondrial genome assembly.
#
# Usage:
#   bash 19_novoplasty_mitochondria.sh <config.txt> [novoplasty_script]
#
# Example:
#   bash 19_novoplasty_mitochondria.sh config/novoplasty_mito_config.txt NOVOPlasty4.3.5.pl
#
# Notes:
# - This is a clean template because the original mito script
#   was not available.
# - Provide a mitochondrial seed sequence from a related species
#   or a conserved mitochondrial gene region.
# ============================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ $# -ge 1 ]]; then
    CONFIG_FILE="$1"
elif [[ -f "config/novoplasty_mito_config.txt" ]]; then
    CONFIG_FILE="config/novoplasty_mito_config.txt"
else
    CONFIG_FILE="${SCRIPT_DIR}/config/novoplasty_mito_config.txt"
fi
NOVOPLASTY_BIN="${2:-NOVOPlasty4.3.5.pl}"

[[ -f "${CONFIG_FILE}" ]] || { echo "Error: config file not found: ${CONFIG_FILE}" >&2; exit 1; }
CONFIG_FILE="$(realpath "${CONFIG_FILE}")"

if [[ -f "${NOVOPLASTY_BIN}" ]]; then
    perl "$(realpath "${NOVOPLASTY_BIN}")" -c "${CONFIG_FILE}"
elif command -v "${NOVOPLASTY_BIN}" >/dev/null 2>&1; then
    perl -S "${NOVOPLASTY_BIN}" -c "${CONFIG_FILE}"
else
    echo "Error: NOVOPlasty not found: ${NOVOPLASTY_BIN}" >&2
    exit 1
fi

echo "NOVOPlasty mitochondrial assembly completed."
