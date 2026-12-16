#!/usr/bin/env python3
# Adds a summary of the AlphaGenome predictions to the integrated functional-evidence workbook
# (Supplementary_Table_chr12_integrated_functional_evidence.xlsx) and writes a copy with the summary.

from pathlib import Path
from shutil import copy2
from math import isfinite
import os

from openpyxl import load_workbook
from openpyxl.styles import Alignment, Font, PatternFill


PUBLICATION_DIR = Path(
    os.environ.get(
        "FINAL_PUBLICATION_DIR",
        "output/final_publication_outputs",
    )
)

INPUT = Path(
    os.environ.get(
        "ALPHAGENOME_SUMMARY_INPUT",
        str(
            PUBLICATION_DIR
            / "tables"
            / "Supplementary_Table_chr12_integrated_functional_evidence.xlsx"
        ),
    )
)

OUTPUT = Path(
    os.environ.get(
        "ALPHAGENOME_SUMMARY_OUTPUT",
        str(
            PUBLICATION_DIR
            / "tables"
            / (
                "Supplementary_Table_chr12_integrated_functional_evidence_"
                "with_AlphaGenome_summary.xlsx"
            )
        ),
    )
)


def number(value) -> float:
    """Convert an Excel value to a finite float; otherwise return 0."""
    try:
        result = float(value)
        return result if isfinite(result) else 0.0
    except (TypeError, ValueError):
        return 0.0


def max_abs(values) -> float:
    return max((abs(number(value)) for value in values), default=0.0)


if not INPUT.exists():
    raise FileNotFoundError(f"Input workbook not found: {INPUT}")

# Copy first so the original workbook is never modified.
copy2(INPUT, OUTPUT)

workbook = load_workbook(OUTPUT)
worksheet = workbook["Integrated_summary"]

headers = {
    cell.value: cell.column
    for cell in worksheet[1]
    if cell.value is not None
}

required = [
    "DNase_Astrocyte_top_rel_delta_AUC",
    "DNase_Putamen_top_rel_delta_AUC",
    "ATAC_MotorNeuron_top_rel_delta_AUC",
    "ATAC_SciaticNerve_top_rel_delta_AUC",
    "RNA_event_summary",
    "Splice_SN_max_abs_logFC",
    "Splice_Putamen_max_abs_logFC",
    "TF_CTCF_retained_peak_count",
    "TF_EZH2_retained_peak_count",
    "Regional_colocalisation_summary",
]

missing = [column for column in required if column not in headers]

if missing:
    raise RuntimeError(
        "Required columns are missing: " + ", ".join(missing)
    )

# Insert the two new columns immediately before regional colocalisation.
insert_at = headers["Regional_colocalisation_summary"]

worksheet.insert_cols(insert_at, amount=2)

score_col = insert_at
summary_col = insert_at + 1

worksheet.cell(1, score_col, "AlphaGenome_evidence_score")
worksheet.cell(1, summary_col, "AlphaGenome_overall_prediction")

# Rebuild the header map after inserting the columns.
headers = {
    cell.value: cell.column
    for cell in worksheet[1]
    if cell.value is not None
}

for row_number in range(2, worksheet.max_row + 1):

    dnase_max = max_abs([
        worksheet.cell(
            row_number,
            headers["DNase_Astrocyte_top_rel_delta_AUC"],
        ).value,
        worksheet.cell(
            row_number,
            headers["DNase_Putamen_top_rel_delta_AUC"],
        ).value,
    ])

    atac_max = max_abs([
        worksheet.cell(
            row_number,
            headers["ATAC_MotorNeuron_top_rel_delta_AUC"],
        ).value,
        worksheet.cell(
            row_number,
            headers["ATAC_SciaticNerve_top_rel_delta_AUC"],
        ).value,
    ])

    rna_event = str(
        worksheet.cell(
            row_number,
            headers["RNA_event_summary"],
        ).value or ""
    ).strip()

    splice_max = max_abs([
        worksheet.cell(
            row_number,
            headers["Splice_SN_max_abs_logFC"],
        ).value,
        worksheet.cell(
            row_number,
            headers["Splice_Putamen_max_abs_logFC"],
        ).value,
    ])

    tf_peak_count = (
        number(
            worksheet.cell(
                row_number,
                headers["TF_CTCF_retained_peak_count"],
            ).value
        )
        +
        number(
            worksheet.cell(
                row_number,
                headers["TF_EZH2_retained_peak_count"],
            ).value
        )
    )

    # Descriptive evidence categories—not statistical significance.
    strong_chromatin = dnase_max >= 0.01 or atac_max >= 0.01
    small_chromatin = (
        not strong_chromatin
        and (dnase_max > 0 or atac_max > 0)
    )
    rna_effect = bool(rna_event)
    splice_effect = splice_max > 0
    tf_effect = tf_peak_count > 0

    # One point per outcome class with retained evidence.
    score = sum([
    strong_chromatin or small_chromatin,
    rna_effect,
    splice_effect,
    tf_effect,
   ])

    if strong_chromatin:
        text = "Predicted chromatin accessibility effect"
    elif small_chromatin:
        text = "Small predicted chromatin accessibility effects"
    else:
        text = "No predicted chromatin accessibility effect"

    additional = []

    if rna_effect:
        additional.append("one small retained RNA event")
    else:
        additional.append("no retained RNA event")

    if splice_effect:
        additional.append("predicted splice-junction effect")
    else:
        additional.append("no predicted splice-junction effect")

    if tf_effect:
        additional.append("retained CTCF or EZH2 peak")
    else:
        additional.append("no retained CTCF or EZH2 peak")

    final_text = text + "; " + "; ".join(additional)

    worksheet.cell(row_number, score_col, score)
    worksheet.cell(row_number, summary_col, final_text)


# Match existing header formatting.
header_fill = PatternFill(
    fill_type="solid",
    fgColor="D9EAF7",
)

for column in (score_col, summary_col):
    cell = worksheet.cell(1, column)
    cell.font = Font(bold=True)
    cell.fill = header_fill
    cell.alignment = Alignment(
        horizontal="center",
        vertical="center",
        wrap_text=True,
    )

for row_number in range(2, worksheet.max_row + 1):
    worksheet.cell(
        row_number,
        score_col,
    ).alignment = Alignment(
        vertical="top",
        horizontal="center",
    )

    worksheet.cell(
        row_number,
        summary_col,
    ).alignment = Alignment(
        vertical="top",
        wrap_text=True,
    )

worksheet.column_dimensions[
    worksheet.cell(1, score_col).column_letter
].width = 24

worksheet.column_dimensions[
    worksheet.cell(1, summary_col).column_letter
].width = 55

workbook.save(OUTPUT)

print("Original workbook preserved:")
print(INPUT)

print("\nNew workbook saved:")
print(OUTPUT)

print("\nAdded columns:")
print("AlphaGenome_evidence_score")
print("AlphaGenome_overall_prediction")
