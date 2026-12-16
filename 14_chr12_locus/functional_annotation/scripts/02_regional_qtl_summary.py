#!/usr/bin/env python3
"""Create a harmonised regional QTL lookup table from manifest-defined files."""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Iterator

import pandas as pd


OUTPUT_COLUMNS = [
    "DATASET",
    "QTL_TYPE",
    "TISSUE",
    "GENE_SYMBOL",
    "ASSEMBLY",
    "CHR",
    "POS",
    "VARIANT",
    "QTL_P",
    "BETA",
    "SE",
    "REF",
    "ALT",
    "SOURCE_FILE",
]

REQUIRED_MANIFEST_COLUMNS = {
    "dataset",
    "qtl_type",
    "tissue",
    "file",
    "chr_col",
    "pos_col",
    "variant_col",
    "p_col",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--chrom", default="chr12")
    parser.add_argument("--start", required=True, type=int)
    parser.add_argument("--end", required=True, type=int)
    parser.add_argument("--assembly", required=True)
    parser.add_argument(
        "--chunksize",
        type=int,
        default=250_000,
        help="Rows read at a time from each QTL file.",
    )
    return parser.parse_args()


def normalise_chromosome(values: pd.Series) -> pd.Series:
    chrom = values.astype(str).str.strip()
    return chrom.where(chrom.str.startswith("chr"), "chr" + chrom)


def table_chunks(path: Path, chunksize: int) -> Iterator[pd.DataFrame]:
    suffixes = {suffix.lower() for suffix in path.suffixes}
    sep = "," if ".csv" in suffixes else "\t"
    yield from pd.read_csv(
        path,
        sep=sep,
        compression="infer",
        low_memory=False,
        chunksize=chunksize,
    )


def optional_values(
    subset: pd.DataFrame, manifest_row: pd.Series, manifest_key: str
) -> pd.Series:
    source = str(manifest_row.get(manifest_key, "")).strip()
    if source and source.lower() != "nan":
        if source not in subset.columns:
            raise ValueError(
                f"{manifest_key} names missing column {source!r} in "
                f"{manifest_row['file']}"
            )
        return subset[source]
    return pd.Series(pd.NA, index=subset.index, dtype="object")


def gene_values(subset: pd.DataFrame, manifest_row: pd.Series) -> pd.Series:
    gene_col = str(manifest_row.get("gene_col", "")).strip()
    if gene_col and gene_col.lower() != "nan":
        if gene_col not in subset.columns:
            raise ValueError(
                f"gene_col names missing column {gene_col!r} in "
                f"{manifest_row['file']}"
            )
        return subset[gene_col].astype(str)

    gene = str(manifest_row.get("gene", "")).strip()
    if gene and gene.lower() != "nan":
        return pd.Series(gene, index=subset.index, dtype="object")

    return pd.Series(pd.NA, index=subset.index, dtype="object")


def validate_manifest(manifest: pd.DataFrame, assembly: str) -> None:
    missing = sorted(REQUIRED_MANIFEST_COLUMNS - set(manifest.columns))
    if missing:
        raise ValueError(f"Manifest is missing required columns: {', '.join(missing)}")

    if not {"gene", "gene_col"}.intersection(manifest.columns):
        raise ValueError("Manifest must contain either a gene or gene_col column")

    for row_number, row in manifest.iterrows():
        gene = str(row.get("gene", "")).strip()
        gene_col = str(row.get("gene_col", "")).strip()
        if not gene and not gene_col:
            raise ValueError(
                f"Manifest row {row_number + 2} must define gene or gene_col"
            )

    if "assembly" in manifest.columns:
        observed = {
            str(value).strip()
            for value in manifest["assembly"].dropna()
            if str(value).strip()
        }
        if observed and observed != {assembly}:
            raise ValueError(
                f"Manifest assembly values {sorted(observed)} do not match "
                f"--assembly {assembly}"
            )


def main() -> None:
    args = parse_args()
    if args.start > args.end:
        raise ValueError("--start must not exceed --end")
    if not args.manifest.is_file():
        raise FileNotFoundError(args.manifest)

    manifest = pd.read_csv(args.manifest, sep="\t", dtype=str).fillna("")
    validate_manifest(manifest, args.assembly)
    output_parts: list[pd.DataFrame] = []

    for _, row in manifest.iterrows():
        path = Path(row["file"]).expanduser()
        if not path.is_absolute():
            path = (args.manifest.parent / path).resolve()
        if not path.is_file():
            raise FileNotFoundError(path)

        required_source_columns = {
            row["chr_col"],
            row["pos_col"],
            row["variant_col"],
            row["p_col"],
        }

        for frame in table_chunks(path, args.chunksize):
            missing = sorted(required_source_columns - set(frame.columns))
            if missing:
                raise ValueError(
                    f"{path} is missing manifest-named columns: {', '.join(missing)}"
                )

            chrom = normalise_chromosome(frame[row["chr_col"]])
            pos = pd.to_numeric(frame[row["pos_col"]], errors="coerce")
            keep = chrom.eq(args.chrom) & pos.between(args.start, args.end)
            if not keep.any():
                continue

            subset = frame.loc[keep].copy()
            result = pd.DataFrame(
                {
                    "DATASET": row["dataset"],
                    "QTL_TYPE": row["qtl_type"],
                    "TISSUE": row["tissue"],
                    "GENE_SYMBOL": gene_values(subset, row).values,
                    "ASSEMBLY": args.assembly,
                    "CHR": chrom.loc[keep].values,
                    "POS": pos.loc[keep].values,
                    "VARIANT": subset[row["variant_col"]].astype(str).values,
                    "QTL_P": pd.to_numeric(
                        subset[row["p_col"]], errors="coerce"
                    ).values,
                    "BETA": optional_values(subset, row, "beta_col").values,
                    "SE": optional_values(subset, row, "se_col").values,
                    "REF": optional_values(subset, row, "ref_col").values,
                    "ALT": optional_values(subset, row, "alt_col").values,
                    "SOURCE_FILE": str(path),
                }
            )
            output_parts.append(result)

    output = (
        pd.concat(output_parts, ignore_index=True)
        if output_parts
        else pd.DataFrame(columns=OUTPUT_COLUMNS)
    )
    if not output.empty:
        output = output.sort_values(
            ["QTL_P", "DATASET", "GENE_SYMBOL"], na_position="last"
        )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    output.to_csv(args.output, sep="\t", index=False, columns=OUTPUT_COLUMNS)

    p_values = pd.to_numeric(output["QTL_P"], errors="coerce")
    print(f"Rows: {len(output)}")
    print(f"P<1e-5: {int((p_values < 1e-5).sum())}")
    print(f"P<5e-8: {int((p_values < 5e-8).sum())}")


if __name__ == "__main__":
    main()
