#!/usr/bin/env python3
"""Align GWAS_EA/GWAS_OA in the chr12 QTL master table to the CAT-PD
summary statistics, keyed on GWAS_VARIANT_ID. effect_allele is native
SAIGE Allele2 (ALT). All numeric fields are verified against the source
and are not modified; the script exits without writing if any differ.
"""
import csv, gzip, sys
from pathlib import Path

master, sumstats, out, report = map(Path, sys.argv[1:5])

ref = {}
with gzip.open(sumstats, "rt", newline="") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        if row["chromosome"] != "12":
            continue
        ref[row["variant_id"]] = row

with master.open(newline="") as fh:
    reader = csv.DictReader(fh, delimiter="\t")
    fields = reader.fieldnames
    rows = list(reader)

swapped = unchanged = blank = 0
problems = []
for r in rows:
    vid = r["GWAS_VARIANT_ID"]
    if not vid:
        blank += 1
        continue
    s = ref.get(vid)
    if s is None:
        problems.append(f"absent from the SAIGE export: {vid}")
        continue
    for mcol, scol in (("GWAS_EAF","effect_allele_frequency"),("GWAS_BETA","beta"),
                       ("GWAS_SE","standard_error"),("GWAS_N","n")):
        if r[mcol] != s[scol]:
            problems.append(f"{vid}: {mcol} {r[mcol]} != {s[scol]}")
    if float(r["GWAS_P"]) != float(s["p_value"]):
        problems.append(f"{vid}: GWAS_P {r['GWAS_P']} != {s['p_value']}")
    if r["GWAS_EA"] == s["effect_allele"]:
        unchanged += 1
    elif r["GWAS_EA"] == s["other_allele"] and r["GWAS_OA"] == s["effect_allele"]:
        r["GWAS_EA"], r["GWAS_OA"] = s["effect_allele"], s["other_allele"]
        swapped += 1
    else:
        problems.append(f"{vid}: alleles {r['GWAS_EA']}/{r['GWAS_OA']} vs {s['effect_allele']}/{s['other_allele']}")

if problems:
    sys.exit("FAILED:\n" + "\n".join(problems[:20]))

with out.open("w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
    w.writeheader(); w.writerows(rows)

report.write_text(
    f"chr12 QTL master table: GWAS allele alignment\n"
    f"source     {master}\n"
    f"reference  {sumstats}\n"
    f"output     {out}\n\n"
    f"rows                     {len(rows)}\n"
    f"rows with a GWAS record  {len(rows)-blank}\n"
    f"rows without             {blank}\n"
    f"GWAS_EA/GWAS_OA swapped  {swapped}\n"
    f"already correct          {unchanged}\n\n"
    f"GWAS_EAF, GWAS_BETA, GWAS_SE, GWAS_P and GWAS_N verified identical to\n"
    f"the SAIGE export for every record; no numeric field was modified.\n")
print(f"rows {len(rows)}  swapped {swapped}  unchanged {unchanged}  no-GWAS {blank}")
