#!/usr/bin/env python3
# Regional plots comparing the CAT-PD chromosome 12 association (chr12:22.0-23.5 Mb; lead
# rs10743448) with the brain eQTL (GTEx v8) and sQTL (BrainSeq, CommonMind) signals; writes PDF/PNG
# plots and the plotted data under QTL_DIR/regional_QTL_plots/.

from pathlib import Path
import csv
import math
import os
import sys

import matplotlib.pyplot as plt


WORK = Path(os.environ.get("QTL_DIR", "output/QTL_lookup"))

OUTDIR = WORK / "regional_QTL_plots"
PDFDIR = OUTDIR / "pdf"
PNGDIR = OUTDIR / "png"
DATADIR = OUTDIR / "data"

for directory in (PDFDIR, PNGDIR, DATADIR):
    directory.mkdir(parents=True, exist_ok=True)

REGION_START = 22_000_000
REGION_END = 23_500_000
GWAS_LEAD_POS = int(os.environ.get("GWAS_LEAD_POS", "23030918"))
GWAS_LEAD_RSID = os.environ.get("GWAS_LEAD_RSID", "rs10743448")

GWAS_FILE = WORK / "chr12_GWAS_for_QTL.tsv"

GTEX_FILE = (
    WORK / "GTEx_v8/results/"
    "GTEx_brain_chr12_eQTL_labelled.tsv"
)

BRAINSEQ_FILE = (
    WORK / "eQTL_Catalogue/brain_sQTL/regional/"
    "BrainSeq_brain_QTD000055.chr12.tsv"
)

COMMONMIND_FILE = (
    WORK / "eQTL_Catalogue/brain_sQTL/regional/"
    "CommonMind_DLPFC_naive_QTD000079.chr12.tsv"
)


def safe_float(value):
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None

    if not math.isfinite(number) or number <= 0:
        return None

    return number


def minus_log10(value):
    p = safe_float(value)
    if p is None:
        return None

    # Avoid infinite values if a file contains exact zero.
    return -math.log10(max(p, 1e-300))


def save_table(path, header, rows):
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)


def save_figure(fig, stem):
    pdf = PDFDIR / f"{stem}.pdf"
    png = PNGDIR / f"{stem}.png"

    fig.savefig(pdf, bbox_inches="tight")
    fig.savefig(png, dpi=300, bbox_inches="tight")
    plt.close(fig)

    print(f"Saved: {pdf}")
    print(f"Saved: {png}")


def plot_single(
    rows,
    title,
    ylabel,
    stem,
    qtl_lead_pos=None,
    qtl_lead_label=None,
):
    if not rows:
        raise RuntimeError(f"No data rows available for: {title}")

    positions = [row[0] for row in rows]
    values = [row[1] for row in rows]

    fig, ax = plt.subplots(figsize=(11, 4.5))

    ax.scatter(
        [p / 1_000_000 for p in positions],
        values,
        s=10,
        alpha=0.65,
        linewidths=0,
    )

    ax.axvline(
        GWAS_LEAD_POS / 1_000_000,
        linestyle="--",
        linewidth=1.2,
        label=GWAS_LEAD_RSID,
    )

    if qtl_lead_pos is not None:
        ax.axvline(
            qtl_lead_pos / 1_000_000,
            linestyle=":",
            linewidth=1.2,
            label=qtl_lead_label or "QTL lead",
        )

    ax.set_xlim(REGION_START / 1_000_000, REGION_END / 1_000_000)
    ax.set_xlabel("Chromosome 12 position (Mb)")
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.grid(axis="y", alpha=0.25)

    if qtl_lead_pos is not None:
        ax.legend(frameon=False)
    else:
        ax.legend(frameon=False)

    save_figure(fig, stem)


# ------------------------------------------------------------
# 1. GWAS regional data
# ------------------------------------------------------------

gwas_rows = []

with GWAS_FILE.open() as handle:
    reader = csv.DictReader(handle, delimiter="\t")

    for row in reader:
        try:
            pos = int(row["POS"])
        except ValueError:
            continue

        y = minus_log10(row["GWAS_P"])

        if (
            y is not None
            and REGION_START <= pos <= REGION_END
        ):
            gwas_rows.append(
                (
                    pos,
                    y,
                    row["RSID"],
                    row["GWAS_P"],
                )
            )

gwas_rows.sort(key=lambda x: x[0])

save_table(
    DATADIR / "GWAS_chr12_plot_data.tsv",
    ["POS", "MINUS_LOG10_P", "RSID", "P"],
    gwas_rows,
)

plot_single(
    [(row[0], row[1]) for row in gwas_rows],
    "CAT-PD GWAS: chromosome 12 regional association",
    "GWAS −log10(P)",
    "01_chr12_GWAS",
)


# ------------------------------------------------------------
# 2. GTEx gene-expression eQTL data
# ------------------------------------------------------------

def read_gtex_gene_tissue(tissue, gene_id):
    rows = []

    with GTEX_FILE.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        for row in reader:
            current_gene = row["GENE_ID"].split(".")[0]

            if row["TISSUE"] != tissue:
                continue

            if current_gene != gene_id:
                continue

            try:
                pos = int(row["POS"])
            except ValueError:
                continue

            y = minus_log10(row["QTL_P"])

            if (
                y is not None
                and REGION_START <= pos <= REGION_END
            ):
                rows.append(
                    (
                        pos,
                        y,
                        row["RSID"],
                        row["QTL_P"],
                    )
                )

    rows.sort(key=lambda x: x[0])
    return rows


gtex_panels = [
    {
        "tissue": "Brain_Amygdala",
        "gene_id": "ENSG00000139163",
        "gene_symbol": "ETNK1",
        "lead_pos": 23_494_475,
        "lead_label": "rs71448685",
        "stem": "02_GTEx_ETNK1_Brain_Amygdala",
    },
    {
        "tissue": "Brain_Cortex",
        "gene_id": "ENSG00000256995",
        "gene_symbol": "LINC02955",
        "lead_pos": 23_493_469,
        "lead_label": "rs11046938",
        "stem": "03_GTEx_LINC02955_Brain_Cortex",
    },
]

for panel in gtex_panels:
    rows = read_gtex_gene_tissue(
        panel["tissue"],
        panel["gene_id"],
    )

    save_table(
        DATADIR / f'{panel["stem"]}_plot_data.tsv',
        ["POS", "MINUS_LOG10_P", "RSID", "P"],
        rows,
    )

    plot_single(
        [(row[0], row[1]) for row in rows],
        (
            f'GTEx v8 {panel["tissue"]}: '
            f'{panel["gene_symbol"]} eQTL'
        ),
        "eQTL −log10(P)",
        panel["stem"],
        qtl_lead_pos=panel["lead_pos"],
        qtl_lead_label=panel["lead_label"],
    )


# ------------------------------------------------------------
# 3. eQTL Catalogue LeafCutter sQTL files
#
# Column definitions:
# 1  molecular_trait_id
# 2  chromosome
# 3  position
# 4  ref
# 5  alt
# 6  variant
# 7  ma_samples
# 8  maf
# 9  pvalue
# 10 beta
# 11 se
# 12 type
# 13 ac
# 14 an
# 15 imputation_r2
# 16 molecular_trait_object_id
# 17 gene_id
# 18 median_tpm
# 19 rsid
# ------------------------------------------------------------

def read_sqtl_trait(path, molecular_trait_id):
    rows = []

    with path.open() as handle:
        reader = csv.reader(handle, delimiter="\t")

        for fields in reader:
            if len(fields) != 19:
                continue

            if fields[0] != molecular_trait_id:
                continue

            try:
                pos = int(fields[2])
            except ValueError:
                continue

            y = minus_log10(fields[8])

            if (
                y is not None
                and REGION_START <= pos <= REGION_END
            ):
                rows.append(
                    (
                        pos,
                        y,
                        fields[18],
                        fields[8],
                    )
                )

    rows.sort(key=lambda x: x[0])
    return rows


sqtl_panels = [
    {
        "path": BRAINSEQ_FILE,
        "study": "BrainSeq",
        "tissue": "brain",
        "gene_symbol": "ST8SIA1",
        "trait": "12:22287293:22333997:clu_47464_-",
        "lead_pos": 22_325_491,
        "lead_label": "rs4762904",
        "stem": "04_BrainSeq_ST8SIA1_sQTL",
    },
    {
        "path": COMMONMIND_FILE,
        "study": "CommonMind",
        "tissue": "DLPFC",
        "gene_symbol": "LINC02955",
        "trait": "12:23057897:23126603:clu_15062_+",
        "lead_pos": 23_126_673,
        "lead_label": "rs11046812",
        "stem": "05_CommonMind_LINC02955_sQTL",
    },
]

for panel in sqtl_panels:
    rows = read_sqtl_trait(
        panel["path"],
        panel["trait"],
    )

    save_table(
        DATADIR / f'{panel["stem"]}_plot_data.tsv',
        ["POS", "MINUS_LOG10_P", "RSID", "P"],
        rows,
    )

    plot_single(
        [(row[0], row[1]) for row in rows],
        (
            f'{panel["study"]} {panel["tissue"]}: '
            f'{panel["gene_symbol"]} sQTL'
        ),
        "sQTL −log10(P)",
        panel["stem"],
        qtl_lead_pos=panel["lead_pos"],
        qtl_lead_label=panel["lead_label"],
    )


# ------------------------------------------------------------
# 4. Combined five-panel supplementary figure
# ------------------------------------------------------------

combined_panels = [
    {
        "rows": [(x[0], x[1]) for x in gwas_rows],
        "title": "A. CAT-PD GWAS",
        "ylabel": "GWAS −log10(P)",
        "qtl_pos": None,
        "qtl_label": None,
    }
]

for panel in gtex_panels:
    rows = read_gtex_gene_tissue(
        panel["tissue"],
        panel["gene_id"],
    )

    combined_panels.append({
        "rows": [(x[0], x[1]) for x in rows],
        "title": (
            f'GTEx {panel["gene_symbol"]}, '
            f'{panel["tissue"]}'
        ),
        "ylabel": "eQTL −log10(P)",
        "qtl_pos": panel["lead_pos"],
        "qtl_label": panel["lead_label"],
    })

for panel in sqtl_panels:
    rows = read_sqtl_trait(
        panel["path"],
        panel["trait"],
    )

    combined_panels.append({
        "rows": [(x[0], x[1]) for x in rows],
        "title": (
            f'{panel["study"]} '
            f'{panel["gene_symbol"]} sQTL'
        ),
        "ylabel": "sQTL −log10(P)",
        "qtl_pos": panel["lead_pos"],
        "qtl_label": panel["lead_label"],
    })

fig, axes = plt.subplots(
    nrows=len(combined_panels),
    ncols=1,
    figsize=(12, 17),
    sharex=True,
)

for index, (ax, panel) in enumerate(
    zip(axes, combined_panels),
    start=1,
):
    positions = [row[0] for row in panel["rows"]]
    values = [row[1] for row in panel["rows"]]

    ax.scatter(
        [p / 1_000_000 for p in positions],
        values,
        s=8,
        alpha=0.65,
        linewidths=0,
    )

    ax.axvline(
        GWAS_LEAD_POS / 1_000_000,
        linestyle="--",
        linewidth=1.1,
        label=GWAS_LEAD_RSID,
    )

    if panel["qtl_pos"] is not None:
        ax.axvline(
            panel["qtl_pos"] / 1_000_000,
            linestyle=":",
            linewidth=1.1,
            label=panel["qtl_label"],
        )

    ax.set_ylabel(panel["ylabel"])
    ax.set_title(panel["title"], loc="left")
    ax.grid(axis="y", alpha=0.22)
    ax.legend(frameon=False, fontsize=8)

axes[-1].set_xlabel("Chromosome 12 position (Mb)")
axes[-1].set_xlim(
    REGION_START / 1_000_000,
    REGION_END / 1_000_000,
)

fig.suptitle(
    (
        "Regional comparison of GWAS, brain eQTL and brain sQTL "
        "associations at the chromosome 12 locus"
    ),
    y=0.995,
)

fig.tight_layout(rect=(0, 0, 1, 0.985))

save_figure(
    fig,
    "06_chr12_combined_GWAS_eQTL_sQTL",
)

print("All plots completed successfully.")
