#!/usr/bin/env python3
# Activity-by-Contact (ABC; Nasser et al 2021) enhancer-gene predictions for the chromosome 12
# high-LD interval: all links, links at the exact variant positions or within 5 kb, neural
# biosamples, links to ETNK1 and LINC02955, and summaries by target gene, biosample and variant.

from pathlib import Path
import os
import sys

import pandas as pd


# ============================================================
# Paths
# ============================================================

WORK = Path(
    os.environ.get(
        "CHROM_DIR",
        "output/13_chromatin_interaction",
    )
)

ABC_FILE = Path(
    os.environ.get(
        "ABC_PREDICTIONS",
        str(
            WORK
            / "downloads/ABC/"
            "AllPredictions_Nasser2021_ABC0.015.txt.gz"
        ),
    )
)

RESULTS = WORK / "results/ABC"
RESULTS.mkdir(parents=True, exist_ok=True)


# ============================================================
# hg19 locus definitions
# ============================================================

# Verified hg19 positions.
VARIANTS = pd.DataFrame(
    [
        ["rs7316156", 23162290],
        ["rs80184703", 23164772],
        ["rs75354144", 23166383],
        ["rs10842093", 23168151],
        ["rs78334131", 23183037],
        ["rs10743448", 23183852],
    ],
    columns=["RSID", "Position_hg19"],
)

# BED-like half-open interval encompassing the six variants,
# with 5 kb padding on both sides.
REGION_CHROM = "chr12"
REGION_START = 23157289
REGION_END = 23188852

# For a sensitivity analysis around each exact SNP.
VARIANT_WINDOW_BP = 5000


# ============================================================
# Brain / neural biosample terminology
# ============================================================

NEURAL_TERMS = [
    "brain",
    "cortex",
    "cortical",
    "neuron",
    "neuronal",
    "neural",
    "astrocyte",
    "oligodendro",
    "microglia",
    "spinal_cord",
    "spinal cord",
    "caudate",
    "putamen",
    "substantia",
    "hippocampus",
    "ganglion",
    "dorsolateral",
    "prefrontal",
    "cerebell",
    "glia",
    "neurosphere",
]


# ============================================================
# Validate input
# ============================================================

if not ABC_FILE.exists():
    raise FileNotFoundError(
        f"ABC file not found: {ABC_FILE}"
    )


# ============================================================
# Read ABC file in chunks
# ============================================================

usecols = [
    "chr",
    "start",
    "end",
    "name",
    "class",
    "activity_base",
    "TargetGene",
    "TargetGeneTSS",
    "TargetGeneExpression",
    "TargetGenePromoterActivityQuantile",
    "TargetGeneIsExpressed",
    "distance",
    "isSelfPromoter",
    "hic_contact",
    "powerlaw_contact",
    "hic_contact_pl_scaled_adj",
    "ABC.Score.Numerator",
    "ABC.Score",
    "powerlaw.Score",
    "CellType",
]

region_chunks = []

print("Reading ABC predictions in chunks...", file=sys.stderr)

reader = pd.read_csv(
    ABC_FILE,
    sep="\t",
    compression="gzip",
    usecols=usecols,
    chunksize=250_000,
    low_memory=False,
)

for chunk_number, chunk in enumerate(reader, start=1):

    chr12 = chunk[
        chunk["chr"].astype(str).eq(REGION_CHROM)
    ].copy()

    if chr12.empty:
        continue

    chr12["start"] = pd.to_numeric(
        chr12["start"],
        errors="coerce",
    )

    chr12["end"] = pd.to_numeric(
        chr12["end"],
        errors="coerce",
    )

    # Half-open interval overlap:
    # enhancer_start < region_end and enhancer_end > region_start
    overlap = chr12[
        (chr12["start"] < REGION_END)
        &
        (chr12["end"] > REGION_START)
    ].copy()

    if not overlap.empty:
        region_chunks.append(overlap)

    if chunk_number % 20 == 0:
        print(
            f"Processed {chunk_number:,} chunks",
            file=sys.stderr,
        )


if region_chunks:
    region = pd.concat(
        region_chunks,
        ignore_index=True,
    )
else:
    region = pd.DataFrame(columns=usecols)


# ============================================================
# Clean and annotate results
# ============================================================

numeric_columns = [
    "start",
    "end",
    "activity_base",
    "TargetGeneTSS",
    "TargetGeneExpression",
    "TargetGenePromoterActivityQuantile",
    "distance",
    "hic_contact",
    "powerlaw_contact",
    "hic_contact_pl_scaled_adj",
    "ABC.Score.Numerator",
    "ABC.Score",
    "powerlaw.Score",
]

for column in numeric_columns:
    if column in region.columns:
        region[column] = pd.to_numeric(
            region[column],
            errors="coerce",
        )


def is_neural_biosample(value: object) -> bool:
    text = str(value).lower()

    return any(
        term in text
        for term in NEURAL_TERMS
    )


region["Neural_or_brain_biosample"] = (
    region["CellType"]
    .apply(is_neural_biosample)
)


# ============================================================
# Flag exact variant and ±5 kb overlaps
# ============================================================

for _, variant in VARIANTS.iterrows():

    rsid = variant["RSID"]
    position = int(variant["Position_hg19"])

    # A SNP at 1-based position P corresponds to BED interval
    # [P-1, P). ABC intervals are BED-like genomic intervals.
    exact_overlap = (
        (region["start"] <= position - 1)
        &
        (region["end"] > position - 1)
    )

    window_overlap = (
        (region["start"] < position + VARIANT_WINDOW_BP)
        &
        (region["end"] > position - VARIANT_WINDOW_BP)
    )

    region[f"{rsid}_exact_overlap"] = exact_overlap
    region[f"{rsid}_within_5kb"] = window_overlap


exact_columns = [
    f"{rsid}_exact_overlap"
    for rsid in VARIANTS["RSID"]
]

window_columns = [
    f"{rsid}_within_5kb"
    for rsid in VARIANTS["RSID"]
]

region["Any_exact_variant_overlap"] = (
    region[exact_columns].any(axis=1)
    if not region.empty
    else False
)

region["Within_5kb_of_any_variant"] = (
    region[window_columns].any(axis=1)
    if not region.empty
    else False
)


def overlapping_rsids(
    row: pd.Series,
    suffix: str,
) -> str:

    matched = []

    for rsid in VARIANTS["RSID"]:

        column = f"{rsid}_{suffix}"

        if bool(row.get(column, False)):
            matched.append(rsid)

    return ";".join(matched)


if not region.empty:

    region["Exact_overlapping_RSIDs"] = region.apply(
        overlapping_rsids,
        axis=1,
        suffix="exact_overlap",
    )

    region["RSIDs_within_5kb"] = region.apply(
        overlapping_rsids,
        axis=1,
        suffix="within_5kb",
    )

else:

    region["Exact_overlapping_RSIDs"] = ""
    region["RSIDs_within_5kb"] = ""


# ============================================================
# Target-gene categories
# ============================================================

region["Target_is_ETNK1"] = (
    region["TargetGene"]
    .astype(str)
    .str.upper()
    .eq("ETNK1")
)

region["Target_is_LINC02955"] = (
    region["TargetGene"]
    .astype(str)
    .str.upper()
    .eq("LINC02955")
)

region["Target_category"] = "Other gene"

region.loc[
    region["Target_is_ETNK1"],
    "Target_category",
] = "ETNK1"

region.loc[
    region["Target_is_LINC02955"],
    "Target_category",
] = "LINC02955"


# ============================================================
# Sort complete regional links
# ============================================================

region = region.sort_values(
    by=[
        "Neural_or_brain_biosample",
        "Target_is_ETNK1",
        "Target_is_LINC02955",
        "ABC.Score",
        "start",
    ],
    ascending=[
        False,
        False,
        False,
        False,
        True,
    ],
    na_position="last",
)


# ============================================================
# Create focused subsets
# ============================================================

exact = region[
    region["Any_exact_variant_overlap"]
].copy()

within_5kb = region[
    region["Within_5kb_of_any_variant"]
].copy()

neural = region[
    region["Neural_or_brain_biosample"]
].copy()

etnk1 = region[
    region["Target_is_ETNK1"]
].copy()

linc02955 = region[
    region["Target_is_LINC02955"]
].copy()

etnk1_or_linc = region[
    region[
        [
            "Target_is_ETNK1",
            "Target_is_LINC02955",
        ]
    ].any(axis=1)
].copy()


# ============================================================
# Summaries
# ============================================================

if region.empty:

    target_summary = pd.DataFrame(
        columns=[
            "TargetGene",
            "N_predictions",
            "N_cell_types",
            "N_neural_predictions",
            "Max_ABC_score",
            "Median_ABC_score",
            "N_exact_variant_overlaps",
            "N_within_5kb",
        ]
    )

else:

    target_summary = (
        region.groupby(
            "TargetGene",
            dropna=False,
        )
        .agg(
            N_predictions=("TargetGene", "size"),
            N_cell_types=("CellType", "nunique"),
            N_neural_predictions=(
                "Neural_or_brain_biosample",
                "sum",
            ),
            Max_ABC_score=("ABC.Score", "max"),
            Median_ABC_score=("ABC.Score", "median"),
            N_exact_variant_overlaps=(
                "Any_exact_variant_overlap",
                "sum",
            ),
            N_within_5kb=(
                "Within_5kb_of_any_variant",
                "sum",
            ),
        )
        .reset_index()
        .sort_values(
            [
                "N_neural_predictions",
                "Max_ABC_score",
                "N_predictions",
            ],
            ascending=[
                False,
                False,
                False,
            ],
        )
    )


biosample_summary = (
    region.groupby(
        [
            "CellType",
            "TargetGene",
            "Neural_or_brain_biosample",
        ],
        dropna=False,
    )
    .agg(
        N_predictions=("TargetGene", "size"),
        Max_ABC_score=("ABC.Score", "max"),
        Median_ABC_score=("ABC.Score", "median"),
        Min_distance_bp=("distance", "min"),
        N_exact_variant_overlaps=(
            "Any_exact_variant_overlap",
            "sum",
        ),
        N_within_5kb=(
            "Within_5kb_of_any_variant",
            "sum",
        ),
    )
    .reset_index()
    .sort_values(
        [
            "Neural_or_brain_biosample",
            "Max_ABC_score",
        ],
        ascending=[
            False,
            False,
        ],
    )
)


# ============================================================
# Variant-level summary
# ============================================================

variant_rows = []

for _, variant in VARIANTS.iterrows():

    rsid = variant["RSID"]

    exact_sub = region[
        region[f"{rsid}_exact_overlap"]
    ]

    near_sub = region[
        region[f"{rsid}_within_5kb"]
    ]

    variant_rows.append(
        {
            "RSID": rsid,
            "Position_hg19": variant["Position_hg19"],
            "N_exact_ABC_links": len(exact_sub),
            "Exact_target_genes": ";".join(
                sorted(
                    set(
                        exact_sub["TargetGene"]
                        .dropna()
                        .astype(str)
                    )
                )
            ),
            "N_exact_neural_ABC_links": int(
                exact_sub[
                    "Neural_or_brain_biosample"
                ].sum()
            ),
            "N_ABC_links_within_5kb": len(near_sub),
            "Targets_within_5kb": ";".join(
                sorted(
                    set(
                        near_sub["TargetGene"]
                        .dropna()
                        .astype(str)
                    )
                )
            ),
            "N_neural_links_within_5kb": int(
                near_sub[
                    "Neural_or_brain_biosample"
                ].sum()
            ),
            "ETNK1_exact_link": bool(
                exact_sub["Target_is_ETNK1"].any()
            ),
            "ETNK1_link_within_5kb": bool(
                near_sub["Target_is_ETNK1"].any()
            ),
            "LINC02955_exact_link": bool(
                exact_sub["Target_is_LINC02955"].any()
            ),
            "LINC02955_link_within_5kb": bool(
                near_sub["Target_is_LINC02955"].any()
            ),
            "Maximum_exact_ABC_score": (
                exact_sub["ABC.Score"].max()
                if not exact_sub.empty
                else pd.NA
            ),
            "Maximum_ABC_score_within_5kb": (
                near_sub["ABC.Score"].max()
                if not near_sub.empty
                else pd.NA
            ),
        }
    )


variant_summary = pd.DataFrame(variant_rows)


# ============================================================
# Save outputs
# ============================================================

outputs = {
    "chr12_PD_highLD_interval_ABC_all_links.tsv":
        region,

    "chr12_PD_highLD_interval_ABC_exact_variant_links.tsv":
        exact,

    "chr12_PD_highLD_interval_ABC_within_5kb.tsv":
        within_5kb,

    "chr12_PD_highLD_interval_ABC_neural_links.tsv":
        neural,

    "chr12_PD_highLD_interval_ABC_ETNK1_links.tsv":
        etnk1,

    "chr12_PD_highLD_interval_ABC_LINC02955_links.tsv":
        linc02955,

    "chr12_PD_highLD_interval_ABC_ETNK1_LINC02955.tsv":
        etnk1_or_linc,

    "chr12_PD_highLD_interval_ABC_target_summary.tsv":
        target_summary,

    "chr12_PD_highLD_interval_ABC_biosample_summary.tsv":
        biosample_summary,

    "chr12_PD_highLD_interval_ABC_variant_summary.tsv":
        variant_summary,
}


for filename, dataframe in outputs.items():

    path = RESULTS / filename

    dataframe.to_csv(
        path,
        sep="\t",
        index=False,
    )

    print(
        f"Saved: {path} "
        f"({len(dataframe):,} rows)"
    )


# ============================================================
# Console report
# ============================================================

print()
print("===== ABC ANALYSIS SUMMARY =====")
print(
    "Regional ABC links:",
    len(region),
)

print(
    "Neural/brain regional links:",
    len(neural),
)

print(
    "Exact variant-overlapping links:",
    len(exact),
)

print(
    "Links within ±5 kb of variants:",
    len(within_5kb),
)

print(
    "ETNK1 regional links:",
    len(etnk1),
)

print(
    "LINC02955 regional links:",
    len(linc02955),
)

print()
print("===== VARIANT SUMMARY =====")

print(
    variant_summary.to_string(
        index=False,
    )
)

print()
print("===== TOP TARGET GENES =====")

print(
    target_summary.head(30).to_string(
        index=False,
    )
)
