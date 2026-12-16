#!/usr/bin/env python3
"""Write the post-extraction PLINK variant order and allele table."""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path
import os
LOCUS = os.environ.get("LOCUS_LABEL", "chr12")
TITLE = os.environ.get("LOCUS_TITLE", "Chromosome 12")


def normalise_id(value: str) -> str:
    return re.sub(r"^chr", "", value.strip(), flags=re.IGNORECASE)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--bim", required=True, type=Path)
    parser.add_argument("--targets", required=True, type=Path)
    parser.add_argument("--extract-output", required=True, type=Path)
    parser.add_argument("--order-output", required=True, type=Path)
    parser.add_argument("--allele-output", required=True, type=Path)
    parser.add_argument("--expected-variants", required=True, type=int)
    args = parser.parse_args()

    target_raw = [
        line.strip()
        for line in args.targets.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    target_normalised = [normalise_id(value) for value in target_raw]
    if len(target_normalised) != args.expected_variants:
        raise SystemExit(
            f"Expected {args.expected_variants} targets; "
            f"found {len(target_normalised)}"
        )
    if len(set(target_normalised)) != len(target_normalised):
        raise SystemExit("Duplicate target IDs")
    target_set = set(target_normalised)

    ordered_rows: list[list[str]] = []
    seen: set[str] = set()
    with args.bim.open("r", encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            fields = line.split()
            if len(fields) < 6:
                raise SystemExit(f"Malformed BIM row {line_number}")
            normalised = normalise_id(fields[1])
            if normalised in target_set:
                if normalised in seen:
                    raise SystemExit(f"Duplicate target in BIM: {fields[1]}")
                seen.add(normalised)
                ordered_rows.append(fields[:6])

    missing = target_set - seen
    if missing:
        raise SystemExit(
            "Reference BIM is missing target variants: "
            + ", ".join(sorted(missing)[:10])
        )
    if len(ordered_rows) != args.expected_variants:
        raise SystemExit(
            f"Expected {args.expected_variants} BIM rows; "
            f"found {len(ordered_rows)}"
        )

    args.order_output.parent.mkdir(parents=True, exist_ok=True)
    args.extract_output.parent.mkdir(parents=True, exist_ok=True)
    args.extract_output.write_text(
        "\n".join(row[1] for row in ordered_rows) + "\n",
        encoding="utf-8",
    )
    args.order_output.write_text(
        "\n".join(row[1] for row in ordered_rows) + "\n",
        encoding="utf-8",
    )
    with args.allele_output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["chromosome", "variant_id", "cm", "position", "A1", "A2"])
        writer.writerows(ordered_rows)

    print(f"{TITLE} reference-panel order")
    print(f"Variants: {len(ordered_rows)}")
    print("PASS: target set is complete and unique in BIM order")


if __name__ == "__main__":
    main()
