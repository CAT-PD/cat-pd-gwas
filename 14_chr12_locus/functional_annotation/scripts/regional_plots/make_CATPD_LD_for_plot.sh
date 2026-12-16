#!/usr/bin/env bash
set -euo pipefail

# Reproduction wrapper reconstructed from the retained PLINK 1.9 log.
# Scientific parameters are copied exactly from rs78334131_CATPD_LD_wide.log.

PACKAGE_ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
source "$PACKAGE_ROOT/config/project.env"

if [[ -z "$CATPD_LD_PREFIX" ]]; then
  printf 'ERROR: CATPD_LD_PREFIX must identify the PLINK 1 binary prefix\n' >&2
  exit 2
fi

for suffix in bed bim fam; do
  if [[ ! -f "$CATPD_LD_PREFIX.$suffix" ]]; then
    printf 'ERROR: missing PLINK input: %s.%s\n' "$CATPD_LD_PREFIX" "$suffix" >&2
    exit 2
  fi
done

mkdir -p "$LD_DIR"
plink \
  --bfile "$CATPD_LD_PREFIX" \
  --r2 \
  --ld-snp chr12:23030103:T:C \
  --ld-window 99999 \
  --ld-window-kb 1000 \
  --ld-window-r2 0 \
  --out "$LD_DIR/rs78334131_CATPD_LD_wide"

python3 - "$LD_DIR/rs78334131_CATPD_LD_wide.ld" "$LD_PLOT_INPUT" <<'PY'
import csv
import sys
from pathlib import Path

source = Path(sys.argv[1])
output = Path(sys.argv[2])

with source.open() as handle:
    header = handle.readline().split()
    rows = [
        dict(zip(header, line.split()))
        for line in handle
        if line.strip()
    ]

required = {"SNP_B", "R2"}
if rows and not required.issubset(rows[0]):
    raise SystemExit(
        "PLINK LD output is missing required fields: "
        + ", ".join(sorted(required))
    )

output.parent.mkdir(parents=True, exist_ok=True)
with output.open("w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow(["variant_id", "r2"])
    for row in rows:
        writer.writerow([row["SNP_B"], row["R2"]])

print(output)
PY
