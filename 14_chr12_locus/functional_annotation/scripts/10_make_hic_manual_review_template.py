#!/usr/bin/env python3
"""Create a blank form for a genuine manual NeuN+ Hi-C browser review."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--reviewer", default="")
    parser.add_argument("--review-date", default="")
    args = parser.parse_args()

    rows: list[dict[str, str]] = []
    for donor in ["H1", "H2", "H3", "H4"]:
        rows.append(
            {
                "Dataset": f"NeuN-plus_{donor}",
                "Accession": "GSE229816",
                "Tissue": "Posterior superior temporal gyrus, BA22p",
                "Nuclei": "NeuN-positive",
                "Assembly": "GRCh38",
                "Coordinates_reviewed": "chr12:23000000-23060000",
                "Displayed_resolution": "2 kb",
                "Loop_track_enabled": "",
                "ETNK1_promoter_contact": "",
                "Assessment": "",
                "Reviewer": args.reviewer,
                "Review_date": args.review_date,
                "Evidence_file": "",
                "Review_status": "PENDING",
                "Review_type": "Qualitative manual browser review",
            }
        )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(args.output, sep="\t", index=False)
    print(args.output)
    print(
        "The form is intentionally PENDING. Complete it only after reviewing "
        "each donor map and saving the supporting evidence."
    )


if __name__ == "__main__":
    main()
