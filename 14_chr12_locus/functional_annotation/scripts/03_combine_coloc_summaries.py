#!/usr/bin/env python3
"""Combine per-comparison coloc summary files into one deterministic table."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    files = sorted(
        path
        for path in args.input_dir.glob("*_summary.tsv")
        if path.resolve() != args.output.resolve()
    )
    if not files:
        raise FileNotFoundError(f"No *_summary.tsv files found in {args.input_dir}")

    tables = [pd.read_csv(path, sep="\t") for path in files]
    combined = pd.concat(tables, ignore_index=True)
    if "ANALYSIS" not in combined.columns:
        raise ValueError("Coloc summary files must contain an ANALYSIS column")
    if combined["ANALYSIS"].duplicated().any():
        duplicates = sorted(
            combined.loc[combined["ANALYSIS"].duplicated(), "ANALYSIS"].astype(str)
        )
        raise ValueError(f"Duplicate colocalisation labels: {duplicates}")

    combined = combined.sort_values("ANALYSIS")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    combined.to_csv(args.output, sep="\t", index=False)
    print(f"Combined {len(files)} comparisons into {args.output}")


if __name__ == "__main__":
    main()
