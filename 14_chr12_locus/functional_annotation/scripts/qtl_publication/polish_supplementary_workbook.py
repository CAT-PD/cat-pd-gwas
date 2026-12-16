#!/usr/bin/env python3
# Formats the regional QTL supplementary workbook and adds the colocalisation summary
# (chr12_coloc_summary.tsv) as a sheet; writes Supplementary_Table_chr12_regional_QTL_final.xlsx.

from pathlib import Path
import os

import pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter


WORK = Path(os.environ.get("QTL_DIR", "output/QTL_lookup"))

table_file = (
    WORK / "publication_outputs/tables/"
    "Supplementary_Table_chr12_regional_QTL.xlsx"
)

coloc_file = (
    WORK / "coloc_results/"
    "chr12_coloc_summary.tsv"
)

output_file = (
    WORK / "publication_outputs/tables/"
    "Supplementary_Table_chr12_regional_QTL_final.xlsx"
)

regional = pd.read_excel(table_file)

coloc = pd.read_csv(
    coloc_file,
    sep="\t",
)

name_map = {
    "GTEx_ETNK1_Brain_Amygdala":
        "GTEx v8 ETNK1 eQTL — amygdala",
    "GTEx_LINC02955_Brain_Cortex":
        "GTEx v8 LINC02955 eQTL — cortex",
    "BrainSeq_ST8SIA1_sQTL":
        "BrainSeq ST8SIA1 sQTL",
    "CommonMind_LINC02955_sQTL":
        "CommonMind LINC02955 sQTL — DLPFC",
}

coloc["Comparison"] = coloc["ANALYSIS"].replace(name_map)

coloc = coloc[[
    "Comparison",
    "N_OVERLAP",
    "QTL_N",
    "PP_H0",
    "PP_H1",
    "PP_H2",
    "PP_H3",
    "PP_H4",
]].copy()

coloc.columns = [
    "Comparison",
    "Overlapping_variants",
    "QTL_sample_size",
    "PP.H0",
    "PP.H1",
    "PP.H2",
    "PP.H3",
    "PP.H4",
]

notes = pd.DataFrame({
    "Item": [
        "Table title",
        "Genome build",
        "Locus",
        "Lead GWAS variant",
        "GWAS sample",
        "QTL resources",
        "LD reference",
        "Colocalisation",
        "Interpretation of PP.H3",
        "Interpretation of PP.H4",
        "Missing CAS LD",
    ],
    "Description": [
        (
            "Regional eQTL and sQTL associations at the "
            "chromosome 12 Parkinson's disease locus."
        ),
        "GRCh38.",
        "Chromosome 12:22,000,000–23,500,000.",
        "rs78334131 at chromosome 12 position 23,030,103.",
        (
            "CAT-PD SAIGE GWAS: 2,328 cases and 3,931 controls; "
            "total N=6,259."
        ),
        (
            "GTEx v8 brain eQTLs and brain sQTL datasets from "
            "BrainSeq and CommonMind via the eQTL Catalogue."
        ),
        (
            "CAS LD calculated using the CAT-PD Central Asian "
            "reference panel."
        ),
        (
            "coloc.abf, coloc version 5.2.3; "
            "p1=1e-4, p2=1e-4, p12=1e-5."
        ),
        "Posterior support for two distinct causal variants.",
        "Posterior support for a shared causal variant.",
        (
            "Blank values indicate that the QTL lead variant "
            "could not be matched to the available CAS LD panel."
        ),
    ],
})

with pd.ExcelWriter(
    output_file,
    engine="openpyxl",
) as writer:
    regional.to_excel(
        writer,
        sheet_name="Regional_QTL",
        index=False,
    )
    coloc.to_excel(
        writer,
        sheet_name="Coloc_summary",
        index=False,
    )
    notes.to_excel(
        writer,
        sheet_name="Notes",
        index=False,
    )

wb = load_workbook(output_file)

header_fill = PatternFill(
    fill_type="solid",
    fgColor="D9EAF7",
)

for ws in wb.worksheets:
    ws.freeze_panes = "A2"
    ws.auto_filter.ref = ws.dimensions

    for cell in ws[1]:
        cell.font = Font(bold=True)
        cell.fill = header_fill
        cell.alignment = Alignment(
            horizontal="center",
            vertical="center",
            wrap_text=True,
        )

    for row in ws.iter_rows(min_row=2):
        for cell in row:
            cell.alignment = Alignment(
                vertical="top",
                wrap_text=True,
            )

    for column_cells in ws.columns:
        max_length = 0
        column_letter = get_column_letter(
            column_cells[0].column
        )

        for cell in column_cells:
            value = "" if cell.value is None else str(cell.value)
            max_length = max(max_length, len(value))

        ws.column_dimensions[column_letter].width = min(
            max(max_length + 2, 10),
            42,
        )

regional_ws = wb["Regional_QTL"]

header_map = {
    cell.value: cell.column
    for cell in regional_ws[1]
}

for header in ["QTL_P", "GWAS_P"]:
    col = header_map[header]

    for row in regional_ws.iter_rows(
        min_row=2,
        min_col=col,
        max_col=col,
    ):
        row[0].number_format = "0.000E+00"

for header in [
    "QTL_MAF",
    "QTL_beta",
    "QTL_SE",
    "GWAS_beta",
    "GWAS_SE",
    "CAS_r2",
]:
    col = header_map[header]

    for row in regional_ws.iter_rows(
        min_row=2,
        min_col=col,
        max_col=col,
    ):
        row[0].number_format = "0.0000"

for header in [
    "Position",
    "Distance_to_rs78334131_bp",
]:
    col = header_map[header]

    for row in regional_ws.iter_rows(
        min_row=2,
        min_col=col,
        max_col=col,
    ):
        row[0].number_format = "0"

coloc_ws = wb["Coloc_summary"]

for row in coloc_ws.iter_rows(
    min_row=2,
    min_col=4,
    max_col=8,
):
    for cell in row:
        cell.number_format = "0.0000"

wb.save(output_file)

print("Saved:", output_file)
print("Sheets:", wb.sheetnames)
