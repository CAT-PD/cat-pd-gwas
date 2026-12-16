#!/usr/bin/env python3
"""Create the two top-peak tables consumed by the integrated-output script.

This transparent reconstruction is based on the retained raw AlphaGenome
per-peak schemas and the final publication-table schema. For each variant and
track, it retains the peak with the largest absolute relative delta AUC.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


RSID_BY_POSITION = {
    23_009_356: "rs7316156",
    23_011_838: "rs80184703",
    23_013_449: "rs75354144",
    23_015_217: "rs10842093",
    23_030_103: "rs78334131",
    23_030_918: "rs10743448",
}


def make_top_table(
    paths: list[Path],
    track_column: str,
    output: Path,
) -> None:
    frames = []
    for path in paths:
        if not path.is_file():
            raise FileNotFoundError(f"AlphaGenome peak file not found: {path}")
        frames.append(pd.read_csv(path))

    data = pd.concat(frames, ignore_index=True)
    required = {
        "chrom",
        "pos",
        "ref",
        "alt",
        track_column,
        "peak_origin",
        "peak_start",
        "peak_end",
        "peak_summit_bp",
        "delta_auc",
        "rel_delta_auc",
        "lfc_auc",
    }
    missing = sorted(required.difference(data.columns))
    if missing:
        raise RuntimeError(
            f"Missing columns for {output.name}: " + ", ".join(missing)
        )

    for column in ("pos", "peak_summit_bp", "rel_delta_auc"):
        data[column] = pd.to_numeric(data[column], errors="coerce")
    data = data.dropna(
        subset=["pos", "peak_summit_bp", "rel_delta_auc", track_column]
    ).copy()
    if data.empty:
        raise RuntimeError(f"No usable AlphaGenome peak rows for {output.name}")

    data["_abs_rel_delta_auc"] = data["rel_delta_auc"].abs()
    data = data.sort_values(
        ["pos", track_column, "_abs_rel_delta_auc", "peak_summit_bp"],
        ascending=[True, True, False, True],
        kind="mergesort",
    )
    top = data.drop_duplicates(["pos", track_column], keep="first").copy()
    top["distance_to_variant_bp"] = (
        top["peak_summit_bp"] - top["pos"]
    ).astype(int)
    top["RSID"] = top["pos"].astype(int).map(RSID_BY_POSITION)

    columns = [
        "chrom",
        "pos",
        "ref",
        "alt",
        track_column,
        "peak_origin",
        "peak_start",
        "peak_end",
        "peak_summit_bp",
        "distance_to_variant_bp",
        "delta_auc",
        "rel_delta_auc",
        "lfc_auc",
        "RSID",
    ]
    output.parent.mkdir(parents=True, exist_ok=True)
    top[columns].to_csv(output, sep="\t", index=False)
    print(output)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    root = args.output_dir

    make_top_table(
        [
            root / "CHR12_PD_dnase_astrocyte.csv",
            root / "CHR12_PD_dnase_putamen.csv",
        ],
        "track_label",
        root / "CHR12_PD_dnase_top_peak_per_variant_track.tsv",
    )
    make_top_table(
        [
            root / "CHR12_PD_atac_motorNeuron.csv",
            root / "CHR12_PD_atac_sciaticNerve.csv",
        ],
        "track",
        root / "CHR12_PD_atac_top_peak_per_variant_track.tsv",
    )


if __name__ == "__main__":
    main()
