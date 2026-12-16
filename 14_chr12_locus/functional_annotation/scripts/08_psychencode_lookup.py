#!/usr/bin/env python3
"""Perform exact six-variant lookups in PsychENCODE cis-eQTL and isoQTL files."""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Iterable

import pandas as pd


CIS_COLUMNS = [
    "gene_id",
    "gene_chr",
    "gene_TSS",
    "gene_TSS_duplicate",
    "strand",
    "number_of_SNPs_tested",
    "SNP_distance_to_TSS",
    "SNP_id",
    "SNP_chr",
    "SNP_start",
    "SNP_end",
    "nominal_pval",
    "regression_slope",
    "top_SNP",
]
ETNK1_ENSEMBL_ID = "ENSG00000139163"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--variants-bed", required=True, type=Path)
    parser.add_argument("--cis-eqtl", required=True, type=Path)
    parser.add_argument("--isoqtl", required=True, type=Path)
    parser.add_argument("--out-dir", required=True, type=Path)
    parser.add_argument("--chunksize", type=int, default=250_000)
    return parser.parse_args()


def normalise_chromosome(values: pd.Series) -> pd.Series:
    chrom = values.astype(str).str.strip()
    return chrom.where(chrom.str.startswith("chr"), "chr" + chrom)


def load_variants(path: Path) -> pd.DataFrame:
    variants = pd.read_csv(
        path,
        sep="\t",
        header=None,
        names=["chrom", "start", "end", "rsid"],
        dtype={"chrom": str, "rsid": str},
    )
    if variants.empty:
        raise ValueError(f"No variants found in {path}")
    if variants["rsid"].duplicated().any():
        raise ValueError(f"Duplicate rsIDs in {path}")
    variants["chrom"] = normalise_chromosome(variants["chrom"])
    variants["end"] = pd.to_numeric(variants["end"], errors="raise")
    return variants


def first_column(columns: Iterable[str], candidates: list[str]) -> str | None:
    available = set(columns)
    return next((column for column in candidates if column in available), None)


def exact_iso_mask(
    frame: pd.DataFrame, variants: pd.DataFrame
) -> tuple[pd.Series, list[str]]:
    id_column = first_column(
        frame.columns,
        ["SNP_id", "snp", "SNP", "rsid", "RSID", "variant_id", "variant"],
    )
    chromosome_column = first_column(
        frame.columns,
        ["SNP_chr", "chr", "CHR", "chrom", "chromosome"],
    )
    position_column = first_column(
        frame.columns,
        ["SNP_start", "SNP_end", "pos", "POS", "position", "bp"],
    )

    masks: list[pd.Series] = []
    methods: list[str] = []
    if id_column:
        masks.append(frame[id_column].astype(str).isin(set(variants["rsid"])))
        methods.append(f"exact {id_column}")
    if chromosome_column and position_column:
        chrom = normalise_chromosome(frame[chromosome_column])
        position = pd.to_numeric(frame[position_column], errors="coerce")
        coordinate_keys = set(zip(variants["chrom"], variants["end"]))
        masks.append(
            pd.Series(
                [
                    (observed_chrom, observed_position) in coordinate_keys
                    for observed_chrom, observed_position in zip(chrom, position)
                ],
                index=frame.index,
            )
        )
        methods.append(f"exact {chromosome_column}+{position_column}")

    if not masks:
        raise ValueError(
            "The isoQTL file has no recognised variant ID column or chromosome/"
            "position column pair. Refusing an inexact text search."
        )

    combined = masks[0].copy()
    for mask in masks[1:]:
        combined |= mask
    return combined, methods


def main() -> None:
    args = parse_args()
    for path in (args.variants_bed, args.cis_eqtl, args.isoqtl):
        if not path.is_file():
            raise FileNotFoundError(path)

    variants = load_variants(args.variants_bed)
    variant_positions = set(variants["end"])
    variant_ids = set(variants["rsid"])
    args.out_dir.mkdir(parents=True, exist_ok=True)

    cis_matches: list[pd.DataFrame] = []
    cis_reader = pd.read_csv(
        args.cis_eqtl,
        sep=r"\s+",
        header=None,
        names=CIS_COLUMNS,
        compression="infer",
        engine="python",
        chunksize=args.chunksize,
    )
    for chunk in cis_reader:
        chromosome = normalise_chromosome(chunk["SNP_chr"])
        position = pd.to_numeric(chunk["SNP_start"], errors="coerce")
        mask = chromosome.eq("chr12") & (
            position.isin(variant_positions)
            | chunk["SNP_id"].astype(str).isin(variant_ids)
        )
        if mask.any():
            cis_matches.append(chunk.loc[mask].copy())

    cis_output = (
        pd.concat(cis_matches, ignore_index=True)
        if cis_matches
        else pd.DataFrame(columns=CIS_COLUMNS)
    )
    cis_path = args.out_dir / "PsychENCODE_six_variants_cis_eQTL.tsv"
    cis_output.to_csv(cis_path, sep="\t", index=False)

    iso_matches: list[pd.DataFrame] = []
    iso_columns: list[str] | None = None
    iso_methods: set[str] = set()
    iso_reader = pd.read_csv(
        args.isoqtl,
        sep="\t",
        dtype=str,
        compression="infer",
        low_memory=False,
        chunksize=args.chunksize,
    )
    for chunk in iso_reader:
        if iso_columns is None:
            iso_columns = list(chunk.columns)
        mask, methods = exact_iso_mask(chunk, variants)
        iso_methods.update(methods)
        if mask.any():
            iso_matches.append(chunk.loc[mask].copy())

    iso_output = (
        pd.concat(iso_matches, ignore_index=True)
        if iso_matches
        else pd.DataFrame(columns=iso_columns or [])
    )
    iso_path = args.out_dir / "PsychENCODE_six_variants_isoQTL.tsv"
    iso_output.to_csv(iso_path, sep="\t", index=False)

    gene_ids = cis_output["gene_id"].astype(str).str.replace(
        r"\..*$", "", regex=True
    )
    etnk1 = cis_output.loc[gene_ids.eq(ETNK1_ENSEMBL_ID)]
    etnk1_p = pd.to_numeric(etnk1["nominal_pval"], errors="coerce")
    minimum_etnk1_p = etnk1_p.min() if not etnk1_p.empty else pd.NA

    print(f"cis-eQTL exact rows: {len(cis_output)}")
    print(f"ETNK1 cis-eQTL rows: {len(etnk1)}")
    print(f"minimum ETNK1 nominal P: {minimum_etnk1_p}")
    print(f"isoQTL exact rows: {len(iso_output)}")
    print(f"isoQTL matching methods: {', '.join(sorted(iso_methods))}")


if __name__ == "__main__":
    main()
