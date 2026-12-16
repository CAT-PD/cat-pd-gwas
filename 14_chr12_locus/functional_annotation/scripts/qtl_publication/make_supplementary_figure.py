#!/usr/bin/env python3

from pathlib import Path
import os
import textwrap

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


# ============================================================
# Lancet Neurology–style plotting defaults
# ============================================================

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": [
        "Arial",
        "Helvetica",
        "DejaVu Sans",
    ],
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.labelsize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "axes.linewidth": 0.7,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


# ============================================================
# Paths
# ============================================================

WORK = Path(os.environ.get("QTL_DIR", "output/QTL_lookup"))

DATA = WORK / "regional_QTL_plots" / "data"

COLOC_FILE = (
    WORK
    / "coloc_results"
    / "chr12_coloc_summary.tsv"
)

OUTDIR = (
    WORK
    / "publication_outputs"
    / "figures"
)

OUTDIR.mkdir(
    parents=True,
    exist_ok=True,
)

PDF = (
    OUTDIR
    / "Supplementary_Figure_chr12_LancetNeurology.pdf"
)

PNG = (
    OUTDIR
    / "Supplementary_Figure_chr12_LancetNeurology.png"
)

TIFF = (
    OUTDIR
    / "Supplementary_Figure_chr12_LancetNeurology.tiff"
)

CAPTION_FILE = (
    WORK
    / "publication_outputs"
    / "Supplementary_Figure_chr12_LancetNeurology_caption.txt"
)


# ============================================================
# Locus settings
# ============================================================

REGION_START = 22_000_000
REGION_END = 23_550_000

GWAS_LEAD_POS = int(os.environ.get("GWAS_LEAD_POS", "23030918"))
GWAS_LEAD_RSID = os.environ.get("GWAS_LEAD_RSID", "rs10743448")

POINT_COLOUR = "#4C92C3"
GWAS_LINE_COLOUR = "#2F2F2F"
QTL_LINE_COLOUR = "#777777"

PP_H3_COLOUR = "#356F9F"
PP_H4_COLOUR = "#A33A3A"

GRID_COLOUR = "#D9D9D9"


# ============================================================
# Helper functions
# ============================================================

def read_plot_data(path: Path) -> pd.DataFrame:
    if not path.exists():
        raise FileNotFoundError(
            f"Plot-data file not found: {path}"
        )

    df = pd.read_csv(
        path,
        sep="\t",
    )

    required = {
        "POS",
        "MINUS_LOG10_P",
    }

    missing = required.difference(df.columns)

    if missing:
        raise RuntimeError(
            f"Missing columns in {path.name}: "
            + ", ".join(sorted(missing))
        )

    df["POS"] = pd.to_numeric(
        df["POS"],
        errors="coerce",
    )

    df["MINUS_LOG10_P"] = pd.to_numeric(
        df["MINUS_LOG10_P"],
        errors="coerce",
    )

    df = (
        df.dropna(
            subset=[
                "POS",
                "MINUS_LOG10_P",
            ]
        )
        .sort_values("POS")
        .reset_index(drop=True)
    )

    if df.empty:
        raise RuntimeError(
            f"No usable rows in {path}"
        )

    return df


def style_axis(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.spines["left"].set_linewidth(0.7)
    ax.spines["bottom"].set_linewidth(0.7)

    ax.tick_params(
        axis="both",
        direction="out",
        length=3,
        width=0.7,
    )

    ax.grid(
        axis="y",
        color=GRID_COLOUR,
        linewidth=0.45,
        alpha=0.55,
    )


def add_panel_label(ax, label: str):
    ax.text(
        -0.060,
        1.035,
        label,
        transform=ax.transAxes,
        fontsize=13,
        fontweight="bold",
        va="bottom",
        ha="left",
    )


def add_bar_labels(
    axis,
    bars,
    values,
):
    for bar, value in zip(bars, values):
        width = bar.get_width()

        y_position = (
            bar.get_y()
            + bar.get_height() / 2
        )

        axis.text(
            min(width + 0.012, 1.015),
            y_position,
            ("<0.001" if float(value) < 0.0005 else f"{float(value):.3f}"),
            va="center",
            ha="left",
            fontsize=8,
        )


# ============================================================
# Regional plot definitions
# ============================================================

panels = [
    {
        "label": "A",
        "title": "CAT-PD GWAS",
        "ylabel": "GWAS −log10(p)",
        "file": (
            DATA
            / "GWAS_chr12_plot_data.tsv"
        ),
        "qtl_pos": None,
        "qtl_label": None,
    },
    {
        "label": "B",
        "title": "GTEx v8 amygdala: ETNK1 eQTL",
        "ylabel": "eQTL −log10(p)",
        "file": (
            DATA
            / "02_GTEx_ETNK1_Brain_Amygdala_plot_data.tsv"
        ),
        "qtl_pos": 23_494_475,
        "qtl_label": "rs71448685",
    },
    {
        "label": "C",
        "title": "GTEx v8 cortex: LINC02955 eQTL",
        "ylabel": "eQTL −log10(p)",
        "file": (
            DATA
            / "03_GTEx_LINC02955_Brain_Cortex_plot_data.tsv"
        ),
        "qtl_pos": 23_493_469,
        "qtl_label": "rs11046938",
    },
    {
        "label": "D",
        "title": "BrainSeq: ST8SIA1 sQTL",
        "ylabel": "sQTL −log10(p)",
        "file": (
            DATA
            / "04_BrainSeq_ST8SIA1_sQTL_plot_data.tsv"
        ),
        "qtl_pos": 22_325_491,
        "qtl_label": "rs4762904",
    },
    {
        "label": "E",
        "title": "CommonMind DLPFC: LINC02955 sQTL",
        "ylabel": "sQTL −log10(p)",
        "file": (
            DATA
            / "05_CommonMind_LINC02955_sQTL_plot_data.tsv"
        ),
        "qtl_pos": 23_126_673,
        "qtl_label": "rs11046812",
    },
]

for panel in panels:
    panel["data"] = read_plot_data(
        panel["file"]
    )


# ============================================================
# Colocalisation data
# ============================================================

if not COLOC_FILE.exists():
    raise FileNotFoundError(
        f"Coloc summary not found: {COLOC_FILE}"
    )

coloc = pd.read_csv(
    COLOC_FILE,
    sep="\t",
)

required_coloc = {
    "ANALYSIS",
    "PP_H3",
    "PP_H4",
}

missing_coloc = required_coloc.difference(
    coloc.columns
)

if missing_coloc:
    raise RuntimeError(
        "Missing coloc columns: "
        + ", ".join(sorted(missing_coloc))
    )

name_map = {
    "GTEx_ETNK1_Brain_Amygdala":
        "GTEx ETNK1—amygdala",
    "GTEx_LINC02955_Brain_Cortex":
        "GTEx LINC02955—cortex",
    "BrainSeq_ST8SIA1_sQTL":
        "BrainSeq ST8SIA1",
    "CommonMind_LINC02955_sQTL":
        "CommonMind LINC02955",
}

coloc["Comparison"] = (
    coloc["ANALYSIS"]
    .replace(name_map)
)

comparison_order = [
    "GTEx ETNK1—amygdala",
    "GTEx LINC02955—cortex",
    "BrainSeq ST8SIA1",
    "CommonMind LINC02955",
]

coloc["Comparison"] = pd.Categorical(
    coloc["Comparison"],
    categories=comparison_order,
    ordered=True,
)

coloc["PP_H3"] = pd.to_numeric(
    coloc["PP_H3"],
    errors="coerce",
)

coloc["PP_H4"] = pd.to_numeric(
    coloc["PP_H4"],
    errors="coerce",
)

coloc = (
    coloc.dropna(
        subset=[
            "PP_H3",
            "PP_H4",
        ]
    )
    .sort_values("Comparison")
    .reset_index(drop=True)
)

if len(coloc) != 4:
    raise RuntimeError(
        "Expected four coloc comparisons, "
        f"but found {len(coloc)}"
    )


# ============================================================
# Figure layout
# ============================================================

fig = plt.figure(
    figsize=(11.8, 16.8)
)

grid = fig.add_gridspec(
    nrows=6,
    ncols=1,
    height_ratios=[
        1,
        1,
        1,
        1,
        1,
        1.18,
    ],
    hspace=0.48,
)


# ============================================================
# Panels A–E
# ============================================================

for index, panel in enumerate(panels):
    ax = fig.add_subplot(
        grid[index, 0]
    )

    data = panel["data"]

    ax.scatter(
        data["POS"] / 1_000_000,
        data["MINUS_LOG10_P"],
        s=7,
        alpha=0.50,
        linewidths=0,
        color=POINT_COLOUR,
        rasterized=True,
        zorder=2,
    )

    ax.axvline(
        GWAS_LEAD_POS / 1_000_000,
        linestyle="--",
        linewidth=1.2,
        color=GWAS_LINE_COLOUR,
        label=GWAS_LEAD_RSID,
        zorder=3,
    )

    if panel["qtl_pos"] is not None:
        ax.axvline(
            panel["qtl_pos"] / 1_000_000,
            linestyle=":",
            linewidth=1.2,
            color=QTL_LINE_COLOUR,
            label=panel["qtl_label"],
            zorder=3,
        )

    # Highlight the GWAS lead variant in panel A.
    if index == 0:
        exact_lead = data[
            data["POS"] == GWAS_LEAD_POS
        ]

        if not exact_lead.empty:
            lead = exact_lead.iloc[0]
        else:
            nearest_index = (
                data["POS"]
                .sub(GWAS_LEAD_POS)
                .abs()
                .idxmin()
            )

            lead = data.loc[nearest_index]

        ax.scatter(
            lead["POS"] / 1_000_000,
            lead["MINUS_LOG10_P"],
            s=42,
            facecolor="white",
            edgecolor="black",
            linewidth=1.0,
            zorder=5,
        )

    ax.set_xlim(
        REGION_START / 1_000_000,
        REGION_END / 1_000_000,
    )

    ax.set_ylabel(
        panel["ylabel"]
    )

    ax.set_title(
        panel["title"],
        loc="left",
        pad=5,
        fontweight="normal",
    )

    style_axis(ax)
    add_panel_label(
        ax,
        panel["label"],
    )

    ax.legend(
        frameon=False,
        loc="upper left",
        ncol=2,
        handlelength=1.8,
        borderaxespad=0.2,
        columnspacing=1.2,
    )

    if index < len(panels) - 1:
        ax.tick_params(
            axis="x",
            labelbottom=False,
        )
    else:
        ax.set_xlabel(
            "Chromosome 12 position (Mb)"
        )


# ============================================================
# Panel F: colocalisation
# ============================================================

ax = fig.add_subplot(
    grid[5, 0]
)

y = np.arange(
    len(coloc)
)

bar_height = 0.34

bars_h3 = ax.barh(
    y - bar_height / 2,
    coloc["PP_H3"],
    height=bar_height,
    label="Distinct causal variants (PP.H3)",
    color=PP_H3_COLOUR,
)

bars_h4 = ax.barh(
    y + bar_height / 2,
    coloc["PP_H4"],
    height=bar_height,
    label="Shared causal variant (PP.H4)",
    color=PP_H4_COLOUR,
)

ax.set_yticks(y)

ax.set_yticklabels(
    [
        textwrap.fill(
            str(value),
            width=32,
        )
        for value in coloc["Comparison"]
    ]
)

ax.set_xlim(
    0,
    1.05,
)

ax.set_xlabel(
    "Posterior probability"
)

ax.set_title(
    "Colocalisation analysis",
    loc="left",
    pad=18,
    fontweight="normal",
)

ax.grid(
    axis="x",
    color=GRID_COLOUR,
    linewidth=0.45,
    alpha=0.55,
)

ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

ax.spines["left"].set_linewidth(0.7)
ax.spines["bottom"].set_linewidth(0.7)

ax.tick_params(
    axis="both",
    direction="out",
    length=3,
    width=0.7,
)

add_panel_label(
    ax,
    "F",
)

ax.legend(
    frameon=False,
    loc="lower center",
    bbox_to_anchor=(0.5, 1.01),
    ncol=2,
    handlelength=1.8,
    columnspacing=1.5,
)

add_bar_labels(
    ax,
    bars_h3,
    coloc["PP_H3"].to_numpy(),
)

add_bar_labels(
    ax,
    bars_h4,
    coloc["PP_H4"].to_numpy(),
)

ax.invert_yaxis()


# ============================================================
# Final spacing and export
# ============================================================

# Lancet-style figure: no title inside the image.
fig.subplots_adjust(
    left=0.19,
    right=0.965,
    top=0.985,
    bottom=0.055,
)

fig.savefig(
    PDF,
    bbox_inches="tight",
)

fig.savefig(
    PNG,
    dpi=400,
    bbox_inches="tight",
)

fig.savefig(
    TIFF,
    dpi=400,
    bbox_inches="tight",
    pil_kwargs={
        "compression": "tiff_lzw"
    },
)

plt.close(fig)


# ============================================================
# Figure caption
# ============================================================

caption = f"""
Figure Sx: Regional comparison of the chromosome 12 Parkinson's
disease association with brain molecular quantitative trait loci

(A) Regional CAT-PD genome-wide association study results.
(B) GTEx v8 amygdala expression quantitative trait locus
associations for ETNK1. (C) GTEx v8 cortex expression
quantitative trait locus associations for LINC02955.
(D) BrainSeq splicing quantitative trait locus associations for
ST8SIA1. (E) CommonMind dorsolateral prefrontal cortex splicing
quantitative trait locus associations for LINC02955.
(F) Posterior probabilities from Bayesian colocalisation
analyses. The dashed vertical line indicates the genome-wide
association study lead variant {GWAS_LEAD_RSID}, and dotted vertical
lines indicate the lead molecular quantitative trait locus
variant in each dataset. PP.H3 denotes support for distinct
causal variants and PP.H4 denotes support for a shared causal
variant. Genomic coordinates refer to GRCh38.
DLPFC=dorsolateral prefrontal cortex. eQTL=expression
quantitative trait locus. GWAS=genome-wide association study.
sQTL=splicing quantitative trait locus.
""".strip()

CAPTION_FILE.write_text(
    caption + "\n"
)


# ============================================================
# Completion message
# ============================================================

print("Saved Lancet Neurology-style figure:")
print(PDF)
print(PNG)
print(TIFF)

print()
print("Saved caption:")
print(CAPTION_FILE)
