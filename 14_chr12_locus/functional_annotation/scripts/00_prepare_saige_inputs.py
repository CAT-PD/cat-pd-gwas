#!/usr/bin/env python3
"""Create chromosome 12 regional and coloc inputs from the SAIGE summary statistics."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import math
from pathlib import Path


REQUIRED = {
    "chromosome", "base_pair_location", "effect_allele", "other_allele",
    "beta", "standard_error", "p_value", "variant_id", "rs_id",
    "effect_allele_frequency", "n",
}


def open_text(path: Path):
    return gzip.open(path, "rt", encoding="utf-8", newline="") if path.suffix == ".gz" else path.open("r", encoding="utf-8", newline="")


def chrom(value: str) -> str:
    value = value.strip()
    return value[3:] if value.lower().startswith("chr") else value


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--sumstats", required=True, type=Path)
    parser.add_argument("--regional-output", required=True, type=Path)
    parser.add_argument("--coloc-output", required=True, type=Path)
    parser.add_argument("--report", required=True, type=Path)
    parser.add_argument("--start", required=True, type=int)
    parser.add_argument("--end", required=True, type=int)
    args = parser.parse_args()

    rows: list[dict[str, str]] = []
    with open_text(args.sumstats) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise SystemExit("SAIGE input has no header")
        missing = REQUIRED - set(reader.fieldnames)
        if missing:
            raise SystemExit("Missing SAIGE columns: " + ", ".join(sorted(missing)))
        fieldnames = reader.fieldnames
        for row in reader:
            if chrom(row["chromosome"]) != "12":
                continue
            position = int(row["base_pair_location"])
            if args.start <= position <= args.end:
                se = float(row["standard_error"])
                if not math.isfinite(se) or se <= 0:
                    raise SystemExit(f"Invalid regional SE at {row['variant_id']}")
                rows.append(row)

    if not rows:
        raise SystemExit("No SAIGE rows found in the chromosome 12 region")
    if len({row["variant_id"] for row in rows}) != len(rows):
        raise SystemExit("Duplicate chromosome 12 regional variant IDs")

    lead = [row for row in rows if row["rs_id"] == "rs78334131"]
    if len(lead) != 1:
        raise SystemExit(f"Expected one rs78334131 row; found {len(lead)}")
    lead = lead[0]
    checks = (
        lead["effect_allele"].upper() == "C",
        lead["other_allele"].upper() == "T",
        math.isclose(float(lead["beta"]), 0.50327, abs_tol=1e-5),
        math.isclose(float(lead["effect_allele_frequency"]), 0.0640963, abs_tol=1e-6),
    )
    if not all(checks):
        raise SystemExit("rs78334131 allele anchor check failed")

    args.regional_output.parent.mkdir(parents=True, exist_ok=True)
    with args.regional_output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    args.coloc_output.parent.mkdir(parents=True, exist_ok=True)
    coloc_fields = ["CHR", "POS", "EA", "OA", "GWAS_BETA", "GWAS_SE", "GWAS_P", "VARIANT_ID", "RSID", "EAF", "N"]
    with args.coloc_output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=coloc_fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({
                "CHR": chrom(row["chromosome"]),
                "POS": row["base_pair_location"],
                "EA": row["effect_allele"].upper(),
                "OA": row["other_allele"].upper(),
                "GWAS_BETA": row["beta"],
                "GWAS_SE": row["standard_error"],
                "GWAS_P": row["p_value"],
                "VARIANT_ID": row["variant_id"],
                "RSID": row["rs_id"],
                "EAF": row["effect_allele_frequency"],
                "N": row["n"],
            })

    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(
        "CAT-PD SAIGE chromosome 12 input preparation\n"
        f"Source: {args.sumstats}\n"
        f"Source SHA256: {sha256(args.sumstats)}\n"
        f"Region: chr12:{args.start}-{args.end}\n"
        f"Regional rows: {len(rows)}\n"
        "Lead anchor: rs78334131 T>C; effect allele C; beta=0.50327; EAF=0.0640963\n"
        "PASS: effect-allele semantics used for plots and colocalisation\n",
        encoding="utf-8",
    )
    print(f"PASS: wrote {len(rows)} chromosome 12 rows")


if __name__ == "__main__":
    main()
