#!/usr/bin/env python3
"""Extract ABC enhancer-gene predictions for the high-LD interval and variants."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--abc", required=True, type=Path)
    parser.add_argument("--variants-bed", required=True, type=Path)
    parser.add_argument("--interval-bed", required=True, type=Path)
    parser.add_argument("--out-dir", required=True, type=Path)
    parser.add_argument("--variant-window", type=int, default=5_000)
    parser.add_argument("--chunksize", type=int, default=250_000)
    return parser.parse_args()


def normalise_chromosome(values: pd.Series) -> pd.Series:
    chrom = values.astype(str).str.strip()
    return chrom.where(chrom.str.startswith("chr"), "chr" + chrom)


def load_bed(path: Path, columns: list[str]) -> pd.DataFrame:
    data = pd.read_csv(path, sep="\t", header=None, names=columns)
    if data.empty:
        raise ValueError(f"No records found in {path}")
    data["chrom"] = normalise_chromosome(data["chrom"])
    data["start"] = pd.to_numeric(data["start"], errors="raise").astype(int)
    data["end"] = pd.to_numeric(data["end"], errors="raise").astype(int)
    return data


def target_present(data: pd.DataFrame, gene: str) -> bool:
    if data.empty:
        return False
    return data["TargetGene"].astype(str).str.upper().eq(gene.upper()).any()


def main() -> None:
    args = parse_args()
    if args.variant_window < 0:
        raise ValueError("--variant-window must be >=0")
    for path in (args.abc, args.variants_bed, args.interval_bed):
        if not path.is_file():
            raise FileNotFoundError(path)

    variants = load_bed(
        args.variants_bed, ["chrom", "start", "end", "rsid"]
    )
    interval = load_bed(
        args.interval_bed, ["chrom", "start", "end", "interval_name"]
    )
    if len(interval) != 1:
        raise ValueError("The interval BED must contain exactly one interval")
    interval_row = interval.iloc[0]
    if not variants["chrom"].eq(interval_row["chrom"]).all():
        raise ValueError("Variants and high-LD interval are on different chromosomes")

    regional_parts: list[pd.DataFrame] = []
    input_columns: list[str] | None = None
    reader = pd.read_csv(
        args.abc,
        sep="\t",
        compression="infer",
        chunksize=args.chunksize,
        low_memory=False,
    )
    for chunk in reader:
        if input_columns is None:
            input_columns = list(chunk.columns)
            required = {"chr", "start", "end", "TargetGene"}
            missing = sorted(required - set(chunk.columns))
            if missing:
                raise ValueError(
                    f"ABC file is missing columns: {', '.join(missing)}"
                )

        chromosome = normalise_chromosome(chunk["chr"])
        start = pd.to_numeric(chunk["start"], errors="coerce")
        end = pd.to_numeric(chunk["end"], errors="coerce")
        keep = (
            chromosome.eq(interval_row["chrom"])
            & start.lt(interval_row["end"])
            & end.gt(interval_row["start"])
        )
        if keep.any():
            selected = chunk.loc[keep].copy()
            selected["chr"] = chromosome.loc[keep].values
            selected["start"] = start.loc[keep].astype(int).values
            selected["end"] = end.loc[keep].astype(int).values
            regional_parts.append(selected)

    regional = (
        pd.concat(regional_parts, ignore_index=True)
        if regional_parts
        else pd.DataFrame(columns=input_columns or [])
    )

    variant_rows: list[dict[str, object]] = []
    for variant in variants.itertuples(index=False):
        if regional.empty:
            exact = regional
            nearby = regional
        else:
            exact = regional[
                regional["start"].le(variant.start)
                & regional["end"].gt(variant.start)
            ]
            window_start = variant.start - args.variant_window
            window_end = variant.end + args.variant_window
            nearby = regional[
                regional["start"].lt(window_end)
                & regional["end"].gt(window_start)
            ]

        variant_rows.append(
            {
                "RSID": variant.rsid,
                "Chromosome": variant.chrom,
                "Position_hg19": variant.end,
                "N_exact_ABC_links": len(exact),
                "N_ABC_links_within_5kb": len(nearby),
                "ETNK1_exact_link": target_present(exact, "ETNK1"),
                "ETNK1_link_within_5kb": target_present(nearby, "ETNK1"),
                "LINC02955_exact_link": target_present(exact, "LINC02955"),
                "LINC02955_link_within_5kb": target_present(
                    nearby, "LINC02955"
                ),
            }
        )

    target_gene_count = (
        regional["TargetGene"].astype(str).nunique()
        if "TargetGene" in regional.columns
        else 0
    )
    region_summary = pd.DataFrame(
        [
            {
                "Assembly": "hg19",
                "Chromosome": interval_row["chrom"],
                "Interval_start_0based": interval_row["start"],
                "Interval_end_0based_exclusive": interval_row["end"],
                "N_regional_ABC_links": len(regional),
                "N_unique_target_genes": target_gene_count,
            }
        ]
    )

    args.out_dir.mkdir(parents=True, exist_ok=True)
    regional.to_csv(
        args.out_dir / "chr12_PD_highLD_interval_ABC_all_links.tsv",
        sep="\t",
        index=False,
    )
    pd.DataFrame(variant_rows).to_csv(
        args.out_dir / "chr12_PD_highLD_interval_ABC_variant_summary.tsv",
        sep="\t",
        index=False,
    )
    region_summary.to_csv(
        args.out_dir / "chr12_PD_highLD_interval_ABC_region_summary.tsv",
        sep="\t",
        index=False,
    )
    print(f"Regional ABC links: {len(regional)}")


if __name__ == "__main__":
    main()
