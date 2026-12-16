#!/usr/bin/env python3
"""Retain one exact VCF record per ordered CHROM:POS:REF:ALT target."""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path
import os
LOCUS = os.environ.get("LOCUS_LABEL", "chr12")
TITLE = os.environ.get("LOCUS_TITLE", "Chromosome 12")


def normalise_chromosome(value: str) -> str:
    return re.sub(r"^chr", "", value.strip(), flags=re.IGNORECASE)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--targets", required=True, type=Path)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--report", required=True, type=Path)
    parser.add_argument("--expected-variants", required=True, type=int)
    parser.add_argument("--expected-samples", required=True, type=int)
    args = parser.parse_args()

    with args.targets.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"vcf_contig", "position", "ref", "alt", "variant_id"}
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise SystemExit("Target-record table has an unexpected schema")
        target_rows = list(reader)

    if len(target_rows) != args.expected_variants:
        raise SystemExit(
            f"Expected {args.expected_variants} targets; "
            f"found {len(target_rows)}"
        )

    ordered_keys: list[tuple[str, int, str, str]] = []
    key_to_variant: dict[tuple[str, int, str, str], str] = {}
    for row in target_rows:
        key = (
            normalise_chromosome(row["vcf_contig"]),
            int(row["position"]),
            row["ref"].upper(),
            row["alt"].upper(),
        )
        if key in key_to_variant:
            raise SystemExit(f"Duplicate target record: {row['variant_id']}")
        ordered_keys.append(key)
        key_to_variant[key] = row["variant_id"]

    retained: dict[tuple[str, int, str, str], str] = {}
    input_records = 0
    additional_position_records = 0
    target_positions = {(key[0], key[1]) for key in ordered_keys}

    with args.input.open("r", encoding="utf-8") as source:
        for line_number, line in enumerate(source, start=1):
            line = line.rstrip("\n")
            if not line:
                continue
            input_records += 1
            fields = line.split("\t")
            expected_columns = 5 + args.expected_samples
            if len(fields) != expected_columns:
                raise SystemExit(
                    f"Dosage row {line_number} has {len(fields)} columns; "
                    f"expected {expected_columns}"
                )
            chrom, pos, _record_id, ref, alt = fields[:5]
            key = (
                normalise_chromosome(chrom),
                int(pos),
                ref.upper(),
                alt.upper(),
            )
            if key in key_to_variant:
                if key in retained:
                    raise SystemExit(
                        "Duplicate exact VCF record for "
                        f"{key_to_variant[key]}"
                    )
                retained[key] = line
            elif (key[0], key[1]) in target_positions:
                additional_position_records += 1

    missing = [key_to_variant[key] for key in ordered_keys if key not in retained]
    if missing:
        preview = ", ".join(missing[:10])
        raise SystemExit(
            f"Missing {len(missing)} requested exact records: {preview}"
        )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8", newline="") as handle:
        for key in ordered_keys:
            handle.write(retained[key] + "\n")

    report = [
        f"{TITLE} exact-record filtering",
        f"Input VCF records: {input_records}",
        f"Exact requested records retained: {len(retained)}",
        (
            "Additional position-overlapping records excluded: "
            f"{additional_position_records}"
        ),
        "Missing requested records: 0",
        f"Output: {args.output}",
        "PASS: one exact record retained for every ordered target",
    ]
    args.report.write_text("\n".join(report) + "\n", encoding="utf-8")
    print("\n".join(report))


if __name__ == "__main__":
    main()

