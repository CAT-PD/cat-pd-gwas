#!/usr/bin/env python3
"""Exclude GWAS records whose unordered allele-pair key is not unique.

run_chr12_coloc_exact.R keys variants on CHR:POS:pmin(EA,OA):pmax(EA,OA).
The unordered pair permits REF/ALT-agnostic matching to QTL data but cannot
distinguish an insertion from the reciprocal deletion at the same position.
Where two distinct records collapse to one key, neither can be attributed to
a QTL match, so both are excluded - the same policy applied to palindromic
variants elsewhere in this project. No record is silently chosen.
"""
import csv, sys
from collections import defaultdict
from pathlib import Path

src, dst, report = map(Path, sys.argv[1:4])

with src.open(newline="") as fh:
    reader = csv.DictReader(fh, delimiter="\t")
    fields = reader.fieldnames
    rows = list(reader)

def key(r):
    a, b = r["EA"], r["OA"]
    return f'{r["CHR"]}:{r["POS"]}:{min(a,b)}:{max(a,b)}'

groups = defaultdict(list)
for r in rows:
    groups[key(r)].append(r)

collide = {k: v for k, v in groups.items() if len(v) > 1}
kept = [r for r in rows if len(groups[key(r)]) == 1]

with dst.open("w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
    w.writeheader(); w.writerows(kept)

lines = [
    "chr12 coloc GWAS input: non-unique allele-pair key exclusion",
    f"source   {src}",
    f"output   {dst}",
    "",
    f"input records    {len(rows)}",
    f"colliding keys   {len(collide)}",
    f"records excluded {len(rows) - len(kept)}",
    f"records retained {len(kept)}",
    "",
    "Key = CHR:POS:pmin(EA,OA):pmax(EA,OA), matching run_chr12_coloc_exact.R.",
    "",
]
for k, v in sorted(collide.items()):
    lines.append(f"EXCLUDED KEY {k}")
    for r in v:
        lines.append(
            f"  variant_id={r['VARIANT_ID']} rsid={r['RSID']} EA={r['EA']} OA={r['OA']} "
            f"beta={r['GWAS_BETA']} se={r['GWAS_SE']} p={r['GWAS_P']} eaf={r['EAF']}")
    lines.append("")
report.write_text("\n".join(lines) + "\n")
print(f"input {len(rows)}  excluded {len(rows)-len(kept)}  retained {len(kept)}")
