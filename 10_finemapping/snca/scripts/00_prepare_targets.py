#!/usr/bin/env python3
"""Validate regional summary statistics and write ordered target files."""

from __future__ import annotations

import argparse
import csv
import math
import re
from pathlib import Path
import os
LOCUS = os.environ.get("LOCUS_LABEL", "chr12")
TITLE = os.environ.get("LOCUS_TITLE", "Chromosome 12")


REQUIRED_COLUMNS = {
    "chromosome",
    "base_pair_location",
    "variant_id",
    "rs_id",
    "effect_allele",
    "other_allele",
    "effect_allele_frequency",
    "beta",
    "standard_error",
    "p_value",
    "n",
}


def normalise_chromosome(value: str) -> str:
    return re.sub(r"^chr", "", value.strip(), flags=re.IGNORECASE)


def parse_variant_id(value: str) -> tuple[str, int, str, str]:
    parts = value.strip().split(":")
    if len(parts) != 4:
        raise ValueError(
            f"Expected CHROM:POS:REF:ALT variant ID; found {value!r}"
        )
    chrom, pos, ref, alt = parts
    return normalise_chromosome(chrom), int(pos), ref.upper(), alt.upper()


def finite_float(value: str, label: str, row_number: int) -> float:
    try:
        result = float(value)
    except ValueError as exc:
        raise ValueError(
            f"Non-numeric {label} at data row {row_number}: {value!r}"
        ) from exc
    if not math.isfinite(result):
        raise ValueError(
            f"Non-finite {label} at data row {row_number}: {value!r}"
        )
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--sumstats", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--vcf-contig", required=True)
    parser.add_argument("--start", required=True, type=int)
    parser.add_argument("--end", required=True, type=int)
    parser.add_argument("--expected-variants", required=True, type=int)
    parser.add_argument("--expected-n", required=True, type=int)
    parser.add_argument("--lead-rs-id", required=True)
    args = parser.parse_args()

    if not args.sumstats.is_file():
        raise SystemExit(f"Summary-statistics file is unreadable: {args.sumstats}")
    if args.start > args.end:
        raise SystemExit("Invalid region: start exceeds end")

    args.outdir.mkdir(parents=True, exist_ok=True)

    with args.sumstats.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise SystemExit("Summary-statistics file has no header")
        missing = sorted(REQUIRED_COLUMNS - set(reader.fieldnames))
        if missing:
            raise SystemExit(
                "Missing summary-statistics columns: " + ", ".join(missing)
            )
        rows = list(reader)

    if len(rows) != args.expected_variants:
        raise SystemExit(
            f"Expected {args.expected_variants} variants; found {len(rows)}"
        )

    target_ids: list[str] = []
    target_records: list[tuple[str, int, str, str, str, str]] = []
    seen_ids: set[str] = set()
    seen_records: set[tuple[str, int, str, str]] = set()
    lead_count = 0

    expected_chrom = normalise_chromosome(args.vcf_contig)

    for row_number, row in enumerate(rows, start=1):
        variant_id = row["variant_id"].strip()
        chrom, pos, ref, alt = parse_variant_id(variant_id)
        row_chrom = normalise_chromosome(row["chromosome"])
        row_pos = int(row["base_pair_location"])

        if chrom != expected_chrom or row_chrom != expected_chrom:
            raise SystemExit(
                f"Unexpected chromosome at data row {row_number}: "
                f"{row['chromosome']!r}, {variant_id!r}"
            )
        if pos != row_pos:
            raise SystemExit(
                f"Position disagreement at data row {row_number}: "
                f"{row_pos} versus {variant_id!r}"
            )
        if not args.start <= pos <= args.end:
            raise SystemExit(
                f"Variant outside configured region at data row {row_number}: "
                f"{variant_id}"
            )
        if "," in alt:
            raise SystemExit(
                f"Multiallelic target ID is unsupported: {variant_id}"
            )

        beta = finite_float(row["beta"], "beta", row_number)
        standard_error = finite_float(
            row["standard_error"], "standard_error", row_number
        )
        p_value = finite_float(row["p_value"], "p_value", row_number)
        frequency = finite_float(
            row["effect_allele_frequency"],
            "effect_allele_frequency",
            row_number,
        )
        sample_size = int(round(finite_float(row["n"], "n", row_number)))

        if standard_error <= 0:
            raise SystemExit(
                f"Non-positive standard error at data row {row_number}"
            )
        if not 0 <= p_value <= 1:
            raise SystemExit(f"Invalid p value at data row {row_number}")
        if not 0 <= frequency <= 1:
            raise SystemExit(
                f"Invalid allele frequency at data row {row_number}"
            )
        if sample_size != args.expected_n:
            raise SystemExit(
                f"Expected n={args.expected_n}; found {sample_size} "
                f"at data row {row_number}"
            )
        if not math.isfinite(beta):
            raise SystemExit(f"Invalid beta at data row {row_number}")

        normalised_id = f"{chrom}:{pos}:{ref}:{alt}"
        record_key = (chrom, pos, ref, alt)
        if normalised_id in seen_ids or record_key in seen_records:
            raise SystemExit(f"Duplicate target record: {variant_id}")
        seen_ids.add(normalised_id)
        seen_records.add(record_key)

        rs_id = row["rs_id"].strip()
        lead_count += int(rs_id == args.lead_rs_id)
        target_ids.append(variant_id)
        target_records.append(
            (args.vcf_contig, pos, ref, alt, variant_id, rs_id)
        )

    if lead_count != 1:
        raise SystemExit(
            f"Expected one {args.lead_rs_id} row; found {lead_count}"
        )

    ids_file = args.outdir / f"{LOCUS}_target_variant_ids.txt"
    regions_file = args.outdir / f"{LOCUS}_target_regions.tsv"
    records_file = args.outdir / f"{LOCUS}_target_records.tsv"
    report_file = args.outdir / f"{LOCUS}_target_preparation_report.txt"

    ids_file.write_text("\n".join(target_ids) + "\n", encoding="utf-8")
    with regions_file.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        for contig, pos, *_ in target_records:
            writer.writerow([contig, pos, pos])
    with records_file.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(
            ["vcf_contig", "position", "ref", "alt", "variant_id", "rs_id"]
        )
        writer.writerows(target_records)

    report = [
        f"{TITLE} target preparation",
        f"Summary statistics: {args.sumstats}",
        f"Configured region: {args.vcf_contig}:{args.start}-{args.end}",
        f"Variants: {len(rows)}",
        f"GWAS sample size: {args.expected_n}",
        f"Lead variant: {args.lead_rs_id}",
        "PASS: schema, numeric fields, positions, sample size, and IDs validated",
    ]
    report_file.write_text("\n".join(report) + "\n", encoding="utf-8")
    print("\n".join(report))


if __name__ == "__main__":
    main()

