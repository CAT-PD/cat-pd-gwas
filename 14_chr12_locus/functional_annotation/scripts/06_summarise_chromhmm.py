#!/usr/bin/env python3
"""Summarise Roadmap brain ChromHMM overlaps for the six variants."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


COLUMNS = [
    "EPIGENOME_ID",
    "TISSUE",
    "VAR_CHR",
    "VAR_START",
    "VAR_END",
    "RSID",
    "STATE_CHR",
    "STATE_START",
    "STATE_END",
    "CHROMHMM_STATE",
    "SCORE",
    "STRAND",
    "THICK_START",
    "THICK_END",
    "RGB",
]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--out-long", required=True, type=Path)
    parser.add_argument("--out-wide", required=True, type=Path)
    args = parser.parse_args()

    data = pd.read_csv(args.input, sep="\t", header=None)
    if data.shape[1] != len(COLUMNS):
        raise ValueError(
            f"Expected {len(COLUMNS)} columns in {args.input}, found {data.shape[1]}"
        )
    data.columns = COLUMNS
    if data.duplicated(["RSID", "EPIGENOME_ID"]).any():
        raise ValueError("Multiple ChromHMM states found for a variant/epigenome pair")

    expected_rows = data["RSID"].nunique() * data["EPIGENOME_ID"].nunique()
    if len(data) != expected_rows:
        raise ValueError(
            f"Incomplete variant-by-epigenome grid: expected {expected_rows}, "
            f"found {len(data)}"
        )

    long_columns = [
        "RSID",
        "EPIGENOME_ID",
        "TISSUE",
        "CHROMHMM_STATE",
        "STATE_START",
        "STATE_END",
    ]
    long_table = data[long_columns].sort_values(["RSID", "EPIGENOME_ID"])
    wide_table = (
        data.assign(
            TISSUE_KEY=data["EPIGENOME_ID"].astype(str) + "_" + data["TISSUE"]
        )
        .pivot(index="RSID", columns="TISSUE_KEY", values="CHROMHMM_STATE")
        .reset_index()
    )

    args.out_long.parent.mkdir(parents=True, exist_ok=True)
    args.out_wide.parent.mkdir(parents=True, exist_ok=True)
    long_table.to_csv(args.out_long, sep="\t", index=False)
    wide_table.to_csv(args.out_wide, sep="\t", index=False)
    print(data["CHROMHMM_STATE"].value_counts().to_string())


if __name__ == "__main__":
    main()
