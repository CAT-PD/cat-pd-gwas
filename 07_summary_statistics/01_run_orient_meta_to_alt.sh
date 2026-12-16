#!/usr/bin/env bash
set -euo pipefail
D=/path/to/project/summary_statistics; DIR="$(cd "$(dirname "$0")" && pwd)"
export R_LIBS_USER=~/R/library
Rscript "$DIR/01_orient_meta_to_alt.R" "$D" 2>&1 | tee "$D/orient_meta_to_alt.log"
cp "$DIR/01_orient_meta_to_alt.R" "$DIR/01_run_orient_meta_to_alt.sh" "$D/"
cd "$D" && sha256sum *.tsv.gz > SHA256SUMS.txt && cat SHA256SUMS.txt && grep -n "METAL and GWAMA" README.txt
