#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG_FILE="${1:-$SCRIPT_DIR/config.R}"
R_SCRIPT="$SCRIPT_DIR/CATPD_beta_beta.R"
ANALYSIS_DIR="${ANALYSIS_DIR:-/path/to/project/Post_GWAS/replication_lookup}"
LOG_DIR="$ANALYSIS_DIR/logs"

mkdir -p "$LOG_DIR"

if ! command -v Rscript >/dev/null 2>&1; then
    echo "ERROR: Rscript is not available."
    echo "Load the appropriate the analysis server R module, then run this command again."
    exit 1
fi

if [[ ! -f "$CONFIG_FILE" ]]; then
    echo "ERROR: Configuration file not found: $CONFIG_FILE"
    exit 1
fi

if [[ ! -f "$R_SCRIPT" ]]; then
    echo "ERROR: R script not found: $R_SCRIPT"
    exit 1
fi

echo "Checking R syntax..."
Rscript -e "parse(file=commandArgs(trailingOnly=TRUE)[1])" "$R_SCRIPT" \
    >/dev/null
echo "R syntax OK"

RUN_LOG="$LOG_DIR/run_beta_beta_$(date +%Y%m%d_%H%M%S).log"

echo "Running CAT-PD beta-beta comparison..."
Rscript "$R_SCRIPT" "$CONFIG_FILE" 2>&1 | tee "$RUN_LOG"

{
    sha256sum "$R_SCRIPT"
    sha256sum "$CONFIG_FILE"
    sha256sum "$SCRIPT_DIR/run_beta_beta.sh"
    sha256sum "$SCRIPT_DIR/README.md"
} > "$LOG_DIR/code_sha256.txt"

echo
echo "Run completed."
echo "Log: $RUN_LOG"
echo "Combined summary:"
column -t -s $'\t' \
    "$ANALYSIS_DIR/outputs/replication_combined_summary.tsv" \
    2>/dev/null || \
    cat "$ANALYSIS_DIR/outputs/replication_combined_summary.tsv"

