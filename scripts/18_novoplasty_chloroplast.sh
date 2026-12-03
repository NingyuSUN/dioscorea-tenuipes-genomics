#!/bin/bash
set -euo pipefail

# ============================================================
# 18_novoplasty_chloroplast.sh
# Run NOVOPlasty for chloroplast genome assembly.
#
# Usage:
#   bash 18_novoplasty_chloroplast.sh <config.txt> [novoplasty_script]
#
# Example:
#   bash 18_novoplasty_chloroplast.sh config/novoplasty_chloroplast_config.txt NOVOPlasty4.3.5.pl
#
# Notes:
# - Edit the config file paths before running
# - The seed sequence can be the reference-guided cp consensus
# ============================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ $# -ge 1 ]]; then
    CONFIG_FILE="$1"
elif [[ -f "config/novoplasty_chloroplast_config.txt" ]]; then
    CONFIG_FILE="config/novoplasty_chloroplast_config.txt"
else
    CONFIG_FILE="${SCRIPT_DIR}/config/novoplasty_chloroplast_config.txt"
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

echo "NOVOPlasty chloroplast assembly completed."
