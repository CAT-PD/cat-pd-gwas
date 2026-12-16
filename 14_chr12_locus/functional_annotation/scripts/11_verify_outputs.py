#!/usr/bin/env python3
"""Audit chromosome 12 post-GWAS outputs without inventing missing evidence."""

from __future__ import annotations

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import platform
import re
import sys
from typing import Any

import pandas as pd


EXPECTED_VARIANTS = {
    "rs7316156",
    "rs80184703",
    "rs75354144",
    "rs10842093",
    "rs78334131",
    "rs10743448",
}
EXPECTED_HIC_DATASETS = {
    "NeuN-plus_H1",
    "NeuN-plus_H2",
    "NeuN-plus_H3",
    "NeuN-plus_H4",
}
VALID_EXPECTATIONS = {
    "qtl",
    "coloc",
    "ccre",
    "chromhmm",
    "alphagenome",
    "figures",
    "psychencode",
    "abc",
    "hic",
}

RESULT_COLUMNS = ["Analysis", "Metric", "Value", "Status", "Source", "Notes"]
ISSUE_COLUMNS = [
    "Severity",
    "Analysis",
    "Issue",
    "Source",
    "Recommended_action",
]
FACT_COLUMNS = [
    "Section",
    "Verified_fact",
    "Value",
    "Source",
    "Manuscript_safe_wording",
]
METHOD_COLUMNS = ["Analysis", "Script", "Parameter_or_signature", "Status"]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--code-root", required=True, type=Path)
    parser.add_argument("--out-dir", required=True, type=Path)
    parser.add_argument("--alphagenome-publication-dir", type=Path)
    parser.add_argument("--coloc-strong-threshold", type=float, default=0.80)
    parser.add_argument(
        "--expect",
        action="append",
        default=[],
        help=(
            "Analysis required for this audit; repeat or use comma-separated "
            f"values from: {', '.join(sorted(VALID_EXPECTATIONS))}"
        ),
    )
    parser.add_argument(
        "--strict",
        action="store_true",
        help="Exit non-zero when a required output fails validation.",
    )
    return parser.parse_args()


def sha256_file(path: Path, block_size: int = 1024 * 1024) -> str:
    digest = sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(block_size), b""):
            digest.update(block)
    return digest.hexdigest()


def finite_float(value: Any) -> float | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def first_column(frame: pd.DataFrame, candidates: list[str]) -> str | None:
    return next((column for column in candidates if column in frame.columns), None)


def read_table(path: Path, **kwargs: Any) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", **kwargs)


def add_result(
    rows: list[dict[str, Any]],
    analysis: str,
    metric: str,
    value: Any,
    source: Path,
    status: str = "PASS",
    notes: str = "",
) -> None:
    rows.append(
        {
            "Analysis": analysis,
            "Metric": metric,
            "Value": value,
            "Status": status,
            "Source": str(source),
            "Notes": notes,
        }
    )


def add_issue(
    rows: list[dict[str, Any]],
    severity: str,
    analysis: str,
    text: str,
    source: Path,
    action: str,
) -> None:
    rows.append(
        {
            "Severity": severity,
            "Analysis": analysis,
            "Issue": text,
            "Source": str(source),
            "Recommended_action": action,
        }
    )


def add_fact(
    rows: list[dict[str, Any]],
    section: str,
    name: str,
    value: Any,
    source: Path,
    wording: str,
) -> None:
    rows.append(
        {
            "Section": section,
            "Verified_fact": name,
            "Value": value,
            "Source": str(source),
            "Manuscript_safe_wording": wording,
        }
    )


def expected_status(expectations: set[str], key: str) -> str:
    return "FAIL" if key in expectations else "SKIP"


def record_missing(
    results: list[dict[str, Any]],
    issues: list[dict[str, Any]],
    expectations: set[str],
    key: str,
    analysis: str,
    path: Path,
) -> None:
    status = expected_status(expectations, key)
    add_result(results, analysis, "Output present", "No", path, status)
    if status == "FAIL":
        add_issue(
            issues,
            "HIGH",
            analysis,
            "A required publication output is missing.",
            path,
            "Generate the output with the archived workflow or remove the "
            "corresponding result from the manuscript.",
        )


def validate_variant_set(
    observed: set[str],
    analysis: str,
    source: Path,
    results: list[dict[str, Any]],
    issues: list[dict[str, Any]],
    require_complete: bool,
) -> bool:
    unexpected = observed - EXPECTED_VARIANTS
    missing = EXPECTED_VARIANTS - observed
    valid = not unexpected and (not require_complete or not missing)
    add_result(
        results,
        analysis,
        "Observed rsIDs",
        "; ".join(sorted(observed)),
        source,
        "PASS" if valid else "FAIL",
    )
    if unexpected:
        add_issue(
            issues,
            "HIGH",
            analysis,
            f"Unexpected variants were present: {sorted(unexpected)}",
            source,
            "Verify genome build, coordinate matching, and source-file provenance.",
        )
    if require_complete and missing:
        add_issue(
            issues,
            "HIGH",
            analysis,
            f"Expected variants were missing: {sorted(missing)}",
            source,
            "Regenerate the output for the fixed six-variant set.",
        )
    return valid


def parse_expectations(values: list[str]) -> set[str]:
    result = {
        token.strip().lower()
        for value in values
        for token in value.split(",")
        if token.strip()
    }
    invalid = result - VALID_EXPECTATIONS
    if invalid:
        raise ValueError(
            f"Unknown --expect values: {sorted(invalid)}; valid values are "
            f"{sorted(VALID_EXPECTATIONS)}"
        )
    return result


def main() -> None:
    args = parse_args()
    if not 0 < args.coloc_strong_threshold < 1:
        raise ValueError("--coloc-strong-threshold must be between 0 and 1")

    expectations = parse_expectations(args.expect)
    root = args.root.resolve()
    code_root = args.code_root.resolve()
    output_dir = args.out_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    qtl_dir = root / "QTL_lookup"
    functional_dir = root / "12_functional_annotation"
    chromatin_dir = root / "13_chromatin_interaction"
    alpha_publication_dir = (
        args.alphagenome_publication_dir.resolve()
        if args.alphagenome_publication_dir
        else None
    )

    files: dict[str, Path] = {
        "variant_tsv": functional_dir / "chr12_six_variants_GRCh38.tsv",
        "qtl_master": qtl_dir / "Master_chr12_QTL_summary.tsv",
        "coloc_summary": qtl_dir / "coloc_results/chr12_coloc_summary.tsv",
        "ccre_all": functional_dir / "chr12_six_variants_ENCODE_cCRE_all.tsv",
        "chromhmm_long": (
            functional_dir / "chr12_six_variants_brain_ChromHMM_summary_long.tsv"
        ),
        "hg19_unmapped": functional_dir / "chr12_six_variants_hg19_unmapped.bed",
        "psych_eqtl": (
            chromatin_dir / "results/PsychENCODE_six_variants_cis_eQTL.tsv"
        ),
        "psych_isoqtl": (
            chromatin_dir / "results/PsychENCODE_six_variants_isoQTL.tsv"
        ),
        "abc_region": (
            chromatin_dir
            / "results/ABC/chr12_PD_highLD_interval_ABC_region_summary.tsv"
        ),
        "abc_variants": (
            chromatin_dir
            / "results/ABC/chr12_PD_highLD_interval_ABC_variant_summary.tsv"
        ),
        "abc_all": (
            chromatin_dir
            / "results/ABC/chr12_PD_highLD_interval_ABC_all_links.tsv"
        ),
        "hic_review": (
            chromatin_dir / "results/3DGenomeBrowser_NeuNplus_manual_review.tsv"
        ),
    }

    if alpha_publication_dir is not None:
        files.update(
            {
                "alpha_integrated_updated": (
                    alpha_publication_dir
                    / "tables/Supplementary_Table_chr12_integrated_functional_"
                    "evidence_with_AlphaGenome_summary.xlsx"
                ),
                "alpha_integrated_original": (
                    alpha_publication_dir
                    / "tables/Supplementary_Table_chr12_integrated_functional_"
                    "evidence.xlsx"
                ),
                "alpha_pdf": (
                    alpha_publication_dir
                    / "figures/Supplementary_Figure_chr12_AlphaGenome_summary.pdf"
                ),
                "alpha_png": (
                    alpha_publication_dir
                    / "figures/Supplementary_Figure_chr12_AlphaGenome_summary.png"
                ),
                "alpha_tiff": (
                    alpha_publication_dir
                    / "figures/Supplementary_Figure_chr12_AlphaGenome_summary.tiff"
                ),
                "regulatory_pdf": (
                    alpha_publication_dir
                    / "figures/Supplementary_Figure_chr12_regulatory_annotation.pdf"
                ),
                "regulatory_png": (
                    alpha_publication_dir
                    / "figures/Supplementary_Figure_chr12_regulatory_annotation.png"
                ),
                "regulatory_tiff": (
                    alpha_publication_dir
                    / "figures/Supplementary_Figure_chr12_regulatory_annotation.tiff"
                ),
                "alpha_caption": (
                    alpha_publication_dir
                    / "Supplementary_Figure_chr12_AlphaGenome_caption.txt"
                ),
                "regulatory_caption": (
                    alpha_publication_dir
                    / "Supplementary_Figure_chr12_regulatory_annotation_caption.txt"
                ),
            }
        )

    output_manifest = output_dir / "chr12_output_file_manifest.tsv"
    code_manifest = output_dir / "chr12_code_file_manifest.tsv"
    summary_path = output_dir / "chr12_verification_summary.tsv"
    provenance_path = output_dir / "chr12_provenance_matrix.tsv"
    report_path = output_dir / "chr12_verification_report.txt"
    json_path = output_dir / "chr12_verification.json"
    issues_path = output_dir / "chr12_issues_requiring_review.tsv"
    methods_path = output_dir / "chr12_methods_parameters_audit.tsv"
    facts_path = output_dir / "chr12_verified_manuscript_facts.tsv"

    output_manifest_rows: list[dict[str, Any]] = []
    for label, path in files.items():
        exists = path.is_file()
        output_manifest_rows.append(
            {
                "Label": label,
                "Path": str(path),
                "Exists": exists,
                "Size_bytes": path.stat().st_size if exists else pd.NA,
                "Modified_time_iso": (
                    pd.Timestamp(path.stat().st_mtime, unit="s").isoformat()
                    if exists
                    else pd.NA
                ),
                "SHA256": sha256_file(path) if exists else pd.NA,
            }
        )
    pd.DataFrame(output_manifest_rows).to_csv(
        output_manifest, sep="\t", index=False
    )

    code_manifest_rows: list[dict[str, Any]] = []
    for path in sorted(code_root.rglob("*")):
        if (
            path.is_file()
            and "__pycache__" not in path.parts
            and not path.name.endswith(".pyc")
        ):
            code_manifest_rows.append(
                {
                    "Relative_path": str(path.relative_to(code_root)),
                    "Size_bytes": path.stat().st_size,
                    "SHA256": sha256_file(path),
                }
            )
    pd.DataFrame(code_manifest_rows).to_csv(
        code_manifest, sep="\t", index=False
    )

    results: list[dict[str, Any]] = []
    issues: list[dict[str, Any]] = []
    facts: list[dict[str, Any]] = []
    methods: list[dict[str, Any]] = []

    # Fixed variant inputs
    variant_file = files["variant_tsv"]
    if variant_file.is_file():
        variants = read_table(variant_file)
        required = {"chrom", "pos", "ref", "alt", "rsid"}
        if required.issubset(variants.columns):
            validate_variant_set(
                set(variants["rsid"].astype(str)),
                "Fixed variant inputs",
                variant_file,
                results,
                issues,
                require_complete=True,
            )
        else:
            add_result(
                results,
                "Fixed variant inputs",
                "Required columns present",
                "No",
                variant_file,
                "FAIL",
            )
    else:
        add_result(
            results,
            "Fixed variant inputs",
            "Output present",
            "No",
            variant_file,
            "FAIL" if expectations else "SKIP",
        )

    # Regional QTL lookup
    qtl_path = files["qtl_master"]
    if not qtl_path.is_file():
        record_missing(
            results,
            issues,
            expectations,
            "qtl",
            "Regional molecular QTL lookup",
            qtl_path,
        )
    else:
        qtl = read_table(qtl_path)
        required = {"DATASET", "QTL_TYPE", "TISSUE", "QTL_P"}
        if not required.issubset(qtl.columns):
            add_result(
                results,
                "Regional molecular QTL lookup",
                "Required columns present",
                "No",
                qtl_path,
                "FAIL",
            )
            add_issue(
                issues,
                "HIGH",
                "Regional molecular QTL lookup",
                f"Missing required columns: {sorted(required - set(qtl.columns))}",
                qtl_path,
                "Regenerate the table with script 02.",
            )
        else:
            p_values = pd.to_numeric(qtl["QTL_P"], errors="coerce")
            n_1e5 = int((p_values < 1e-5).sum())
            n_5e8 = int((p_values < 5e-8).sum())
            add_result(
                results,
                "Regional molecular QTL lookup",
                "Rows",
                len(qtl),
                qtl_path,
            )
            add_result(
                results,
                "Regional molecular QTL lookup",
                "Rows with QTL P<1e-5",
                n_1e5,
                qtl_path,
            )
            add_result(
                results,
                "Regional molecular QTL lookup",
                "Rows with QTL P<5e-8",
                n_5e8,
                qtl_path,
            )
            add_fact(
                facts,
                "QTL results",
                "Records with P<1e-5",
                n_1e5,
                qtl_path,
                f"The regional lookup identified {n_1e5} QTL records with "
                "P<1×10⁻⁵.",
            )
            add_fact(
                facts,
                "QTL results",
                "Records with P<5e-8",
                n_5e8,
                qtl_path,
                f"{n_5e8} QTL records reached P<5×10⁻⁸.",
            )

    # Colocalisation
    coloc_path = files["coloc_summary"]
    if not coloc_path.is_file():
        record_missing(
            results,
            issues,
            expectations,
            "coloc",
            "Bayesian colocalisation",
            coloc_path,
        )
    else:
        coloc = read_table(coloc_path)
        required = {
            "ANALYSIS",
            "N_OVERLAP",
            "PP_H0",
            "PP_H1",
            "PP_H2",
            "PP_H3",
            "PP_H4",
        }
        if not required.issubset(coloc.columns) or coloc.empty:
            add_result(
                results,
                "Bayesian colocalisation",
                "Valid summary structure",
                "No",
                coloc_path,
                "FAIL",
            )
        else:
            posterior_columns = ["PP_H0", "PP_H1", "PP_H2", "PP_H3", "PP_H4"]
            posteriors = coloc[posterior_columns].apply(
                pd.to_numeric, errors="coerce"
            )
            valid_rows = (
                posteriors.notna().all(axis=1)
                & posteriors.ge(0).all(axis=1)
                & posteriors.le(1).all(axis=1)
                & posteriors.sum(axis=1).sub(1).abs().le(0.01)
            )
            duplicate_labels = coloc["ANALYSIS"].astype(str).duplicated().any()
            valid = bool(valid_rows.all()) and not duplicate_labels
            add_result(
                results,
                "Bayesian colocalisation",
                "Posterior rows structurally valid",
                f"{int(valid_rows.sum())}/{len(coloc)}",
                coloc_path,
                "PASS" if valid else "FAIL",
            )
            if valid:
                max_h4 = float(posteriors["PP_H4"].max())
                add_result(
                    results,
                    "Bayesian colocalisation",
                    "Maximum PP.H4",
                    max_h4,
                    coloc_path,
                )
                if max_h4 >= args.coloc_strong_threshold:
                    wording = (
                        "At least one comparison provided strong support for "
                        f"colocalisation (maximum PP.H4={max_h4:.3f}; "
                        f"prespecified threshold ≥{args.coloc_strong_threshold:.2f})."
                    )
                else:
                    wording = (
                        "No comparison met the prespecified threshold for strong "
                        f"colocalisation support (maximum PP.H4={max_h4:.3f}; "
                        f"threshold ≥{args.coloc_strong_threshold:.2f})."
                    )
                add_fact(
                    facts,
                    "Colocalisation results",
                    "Maximum PP.H4",
                    max_h4,
                    coloc_path,
                    wording,
                )
            else:
                add_issue(
                    issues,
                    "HIGH",
                    "Bayesian colocalisation",
                    "Posterior probabilities were missing, out of range, did not "
                    "sum to approximately one, or analysis labels were duplicated.",
                    coloc_path,
                    "Inspect and regenerate the colocalisation summary.",
                )

    # ENCODE cCRE
    ccre_path = files["ccre_all"]
    if not ccre_path.is_file():
        record_missing(
            results,
            issues,
            expectations,
            "ccre",
            "ENCODE cCRE overlap",
            ccre_path,
        )
    else:
        ccre = read_table(ccre_path, header=None)
        if ccre.shape[1] < 5:
            add_result(
                results,
                "ENCODE cCRE overlap",
                "Valid bedtools -wao structure",
                "No",
                ccre_path,
                "FAIL",
            )
        else:
            observed = set(ccre.iloc[:, 3].astype(str))
            valid = validate_variant_set(
                observed,
                "ENCODE cCRE overlap",
                ccre_path,
                results,
                issues,
                require_complete=True,
            )
            overlap_bp = pd.to_numeric(ccre.iloc[:, -1], errors="coerce")
            overlap_rows = int(overlap_bp.gt(0).sum())
            overlap_variants = (
                int(ccre.loc[overlap_bp.gt(0), 3].astype(str).nunique())
                if overlap_rows
                else 0
            )
            add_result(
                results,
                "ENCODE cCRE overlap",
                "Direct overlap rows",
                overlap_rows,
                ccre_path,
            )
            if valid:
                add_fact(
                    facts,
                    "Regulatory annotation",
                    "Variants overlapping cCREs",
                    overlap_variants,
                    ccre_path,
                    (
                        "None of the six prioritised variants directly overlapped "
                        "an ENCODE candidate cis-regulatory element."
                        if overlap_variants == 0
                        else f"{overlap_variants} of the six prioritised variants "
                        "directly overlapped an ENCODE candidate cis-regulatory "
                        "element."
                    ),
                )

    # Brain ChromHMM
    chromhmm_path = files["chromhmm_long"]
    if not chromhmm_path.is_file():
        record_missing(
            results,
            issues,
            expectations,
            "chromhmm",
            "Brain ChromHMM",
            chromhmm_path,
        )
    else:
        chromhmm = read_table(chromhmm_path)
        required = {"RSID", "EPIGENOME_ID", "TISSUE", "CHROMHMM_STATE"}
        if not required.issubset(chromhmm.columns):
            add_result(
                results,
                "Brain ChromHMM",
                "Required columns present",
                "No",
                chromhmm_path,
                "FAIL",
            )
        else:
            variant_valid = validate_variant_set(
                set(chromhmm["RSID"].astype(str)),
                "Brain ChromHMM",
                chromhmm_path,
                results,
                issues,
                require_complete=True,
            )
            pair_count = chromhmm[["RSID", "EPIGENOME_ID"]].drop_duplicates().shape[0]
            grid_valid = (
                len(chromhmm) == 48
                and pair_count == 48
                and chromhmm["EPIGENOME_ID"].nunique() == 8
            )
            add_result(
                results,
                "Brain ChromHMM",
                "Complete 6×8 annotation grid",
                f"{len(chromhmm)} rows",
                chromhmm_path,
                "PASS" if grid_valid else "FAIL",
            )
            if variant_valid and grid_valid:
                state_counts = (
                    chromhmm["CHROMHMM_STATE"].astype(str).value_counts().to_dict()
                )
                add_result(
                    results,
                    "Brain ChromHMM",
                    "State counts",
                    json.dumps(state_counts, sort_keys=True),
                    chromhmm_path,
                )
                add_fact(
                    facts,
                    "Regulatory annotation",
                    "ChromHMM state distribution",
                    json.dumps(state_counts, sort_keys=True),
                    chromhmm_path,
                    "Across 48 variant-by-epigenome annotations, the observed "
                    f"ChromHMM state counts were {json.dumps(state_counts, sort_keys=True)}.",
                )

    unmapped_path = files["hg19_unmapped"]
    if unmapped_path.is_file():
        unmapped_records = [
            line
            for line in unmapped_path.read_text(errors="replace").splitlines()
            if line.strip() and not line.startswith("#")
        ]
        add_result(
            results,
            "Genome-build conversion",
            "Unmapped variants after liftOver",
            len(unmapped_records),
            unmapped_path,
            "PASS" if not unmapped_records else "FAIL",
        )

    # AlphaGenome integrated table
    if alpha_publication_dir is None:
        if "alphagenome" in expectations or "figures" in expectations:
            add_result(
                results,
                "AlphaGenome integrated analysis",
                "Publication directory configured",
                "No",
                root,
                "FAIL",
            )
            add_issue(
                issues,
                "HIGH",
                "AlphaGenome integrated analysis",
                "AlphaGenome publication outputs were required but no directory "
                "was configured.",
                root,
                "Pass --alphagenome-publication-dir.",
            )
    else:
        updated = files["alpha_integrated_updated"]
        original = files["alpha_integrated_original"]
        workbook = updated if updated.is_file() else original
        if not workbook.is_file():
            record_missing(
                results,
                issues,
                expectations,
                "alphagenome",
                "AlphaGenome integrated analysis",
                workbook,
            )
        else:
            try:
                integrated = pd.read_excel(workbook, sheet_name="Integrated_summary")
            except Exception as exc:
                integrated = pd.DataFrame()
                add_issue(
                    issues,
                    "HIGH",
                    "AlphaGenome integrated analysis",
                    f"Could not read Integrated_summary: {exc}",
                    workbook,
                    "Regenerate or repair the integrated workbook.",
                )
            if integrated.empty or "RSID" not in integrated.columns:
                add_result(
                    results,
                    "AlphaGenome integrated analysis",
                    "Valid Integrated_summary",
                    "No",
                    workbook,
                    "FAIL",
                )
            else:
                variant_valid = validate_variant_set(
                    set(integrated["RSID"].astype(str)),
                    "AlphaGenome integrated analysis",
                    workbook,
                    results,
                    issues,
                    require_complete=True,
                )
                add_result(
                    results,
                    "AlphaGenome integrated analysis",
                    "Variant rows",
                    len(integrated),
                    workbook,
                    "PASS" if variant_valid and len(integrated) == 6 else "FAIL",
                )

                splice_columns = [
                    column
                    for column in [
                        "Splice_SN_max_abs_logFC",
                        "Splice_Putamen_max_abs_logFC",
                    ]
                    if column in integrated.columns
                ]
                if len(splice_columns) == 2:
                    splice_values = integrated[splice_columns].apply(
                        pd.to_numeric, errors="coerce"
                    )
                    if splice_values.notna().all().all():
                        splice_count = int(
                            splice_values.abs().max(axis=1).gt(0).sum()
                        )
                        add_fact(
                            facts,
                            "AlphaGenome results",
                            "Variants with retained splice effect",
                            splice_count,
                            workbook,
                            (
                                "No prioritised variant showed a retained "
                                "splice-junction effect in substantia nigra or putamen."
                                if splice_count == 0
                                else f"{splice_count} prioritised variants showed a "
                                "retained splice-junction effect."
                            ),
                        )

                tf_columns = [
                    column
                    for column in [
                        "TF_CTCF_retained_peak_count",
                        "TF_EZH2_retained_peak_count",
                    ]
                    if column in integrated.columns
                ]
                if len(tf_columns) == 2:
                    tf_values = integrated[tf_columns].apply(
                        pd.to_numeric, errors="coerce"
                    )
                    if tf_values.notna().all().all():
                        tf_count = int(tf_values.sum(axis=1).gt(0).sum())
                        add_fact(
                            facts,
                            "AlphaGenome results",
                            "Variants with retained TF peak",
                            tf_count,
                            workbook,
                            (
                                "No prioritised variant had a retained CTCF or "
                                "EZH2 peak."
                                if tf_count == 0
                                else f"{tf_count} prioritised variants had a retained "
                                "CTCF or EZH2 peak."
                            ),
                        )

        for label, key in [
            ("AlphaGenome PDF", "alpha_pdf"),
            ("AlphaGenome PNG", "alpha_png"),
            ("AlphaGenome TIFF", "alpha_tiff"),
            ("Regulatory PDF", "regulatory_pdf"),
            ("Regulatory PNG", "regulatory_png"),
            ("Regulatory TIFF", "regulatory_tiff"),
            ("AlphaGenome caption", "alpha_caption"),
            ("Regulatory caption", "regulatory_caption"),
        ]:
            path = files[key]
            exists = path.is_file()
            add_result(
                results,
                "Publication figures",
                f"{label} present",
                "Yes" if exists else "No",
                path,
                "PASS" if exists else expected_status(expectations, "figures"),
            )

    # PsychENCODE
    psych_path = files["psych_eqtl"]
    iso_path = files["psych_isoqtl"]
    if not psych_path.is_file():
        record_missing(
            results,
            issues,
            expectations,
            "psychencode",
            "PsychENCODE cis-eQTL",
            psych_path,
        )
    else:
        psych = read_table(psych_path, dtype=str)
        required = {
            "gene_id",
            "SNP_id",
            "SNP_chr",
            "SNP_start",
            "nominal_pval",
            "regression_slope",
        }
        if not required.issubset(psych.columns):
            add_result(
                results,
                "PsychENCODE cis-eQTL",
                "Required columns present",
                "No",
                psych_path,
                "FAIL",
            )
        else:
            observed_ids = {
                value
                for value in psych["SNP_id"].astype(str)
                if value in EXPECTED_VARIANTS
            }
            unexpected_rsids = {
                value
                for value in psych["SNP_id"].astype(str)
                if value.startswith("rs") and value not in EXPECTED_VARIANTS
            }
            valid = not unexpected_rsids
            add_result(
                results,
                "PsychENCODE cis-eQTL",
                "Exact matched rows",
                len(psych),
                psych_path,
                "PASS" if valid else "FAIL",
            )
            gene_ids = psych["gene_id"].astype(str).str.replace(
                r"\..*$", "", regex=True
            )
            etnk1 = psych.loc[gene_ids.eq("ENSG00000139163")]
            add_result(
                results,
                "PsychENCODE cis-eQTL",
                "ETNK1-targeting rows",
                len(etnk1),
                psych_path,
            )
            if valid:
                add_fact(
                    facts,
                    "PsychENCODE results",
                    "ETNK1-targeting rows",
                    len(etnk1),
                    psych_path,
                    f"{len(etnk1)} exact PsychENCODE cis-eQTL records targeted "
                    "ETNK1; these are lookup results and not evidence of "
                    "colocalisation.",
                )
            if observed_ids:
                validate_variant_set(
                    observed_ids,
                    "PsychENCODE cis-eQTL",
                    psych_path,
                    results,
                    issues,
                    require_complete=False,
                )

    if not iso_path.is_file():
        record_missing(
            results,
            issues,
            expectations,
            "psychencode",
            "PsychENCODE isoQTL",
            iso_path,
        )
    else:
        iso = read_table(iso_path, dtype=str)
        id_column = first_column(
            iso,
            ["SNP_id", "snp", "SNP", "rsid", "RSID", "variant_id", "variant"],
        )
        chromosome_column = first_column(
            iso, ["SNP_chr", "chr", "CHR", "chrom", "chromosome"]
        )
        position_column = first_column(
            iso, ["SNP_start", "SNP_end", "pos", "POS", "position", "bp"]
        )
        valid = True
        if id_column and not iso.empty:
            unexpected = {
                value
                for value in iso[id_column].astype(str)
                if value.startswith("rs") and value not in EXPECTED_VARIANTS
            }
            valid &= not unexpected
        if not id_column and not (chromosome_column and position_column):
            valid = False
        add_result(
            results,
            "PsychENCODE isoQTL",
            "Exact matched rows",
            len(iso),
            iso_path,
            "PASS" if valid else "FAIL",
        )
        if valid:
            add_fact(
                facts,
                "PsychENCODE results",
                "Exact six-variant isoQTL matches",
                len(iso),
                iso_path,
                (
                    "No exact PsychENCODE isoQTL match was identified for the "
                    "six prioritised variants."
                    if len(iso) == 0
                    else f"{len(iso)} exact PsychENCODE isoQTL records matched "
                    "the six prioritised variants."
                ),
            )

    # ABC enhancer-gene predictions
    abc_region_path = files["abc_region"]
    abc_variant_path = files["abc_variants"]
    if not abc_region_path.is_file() or not abc_variant_path.is_file():
        missing_path = (
            abc_region_path if not abc_region_path.is_file() else abc_variant_path
        )
        record_missing(
            results,
            issues,
            expectations,
            "abc",
            "ABC enhancer-gene analysis",
            missing_path,
        )
    else:
        abc_region = read_table(abc_region_path)
        abc_variants = read_table(abc_variant_path)
        required_region = {"N_regional_ABC_links", "N_unique_target_genes"}
        required_variants = {
            "RSID",
            "N_exact_ABC_links",
            "N_ABC_links_within_5kb",
        }
        valid_structure = (
            len(abc_region) == 1
            and required_region.issubset(abc_region.columns)
            and required_variants.issubset(abc_variants.columns)
        )
        if not valid_structure:
            add_result(
                results,
                "ABC enhancer-gene analysis",
                "Valid summary structure",
                "No",
                abc_variant_path,
                "FAIL",
            )
        else:
            variant_valid = validate_variant_set(
                set(abc_variants["RSID"].astype(str)),
                "ABC enhancer-gene analysis",
                abc_variant_path,
                results,
                issues,
                require_complete=True,
            )
            regional_count = int(
                pd.to_numeric(
                    abc_region["N_regional_ABC_links"], errors="raise"
                ).iloc[0]
            )
            target_count = int(
                pd.to_numeric(
                    abc_region["N_unique_target_genes"], errors="raise"
                ).iloc[0]
            )
            exact_count = int(
                pd.to_numeric(
                    abc_variants["N_exact_ABC_links"], errors="coerce"
                )
                .fillna(0)
                .sum()
            )
            nearby_count = int(
                pd.to_numeric(
                    abc_variants["N_ABC_links_within_5kb"], errors="coerce"
                )
                .fillna(0)
                .sum()
            )
            add_result(
                results,
                "ABC enhancer-gene analysis",
                "Regional ABC prediction rows",
                regional_count,
                abc_region_path,
            )
            add_result(
                results,
                "ABC enhancer-gene analysis",
                "Unique regional target genes",
                target_count,
                abc_region_path,
            )
            add_result(
                results,
                "ABC enhancer-gene analysis",
                "Summed exact variant-link overlaps",
                exact_count,
                abc_variant_path,
            )
            add_result(
                results,
                "ABC enhancer-gene analysis",
                "Summed variant-link overlaps within 5 kb",
                nearby_count,
                abc_variant_path,
            )
            if variant_valid:
                add_fact(
                    facts,
                    "Chromatin interaction results",
                    "Regional ABC prediction rows",
                    regional_count,
                    abc_region_path,
                    (
                        "No ABC enhancer–gene prediction overlapped the "
                        "prespecified high-LD interval."
                        if regional_count == 0
                        else f"{regional_count} ABC enhancer–gene prediction "
                        "rows overlapped the prespecified high-LD interval."
                    ),
                )
                add_fact(
                    facts,
                    "Chromatin interaction results",
                    "Exact variant-link overlaps",
                    exact_count,
                    abc_variant_path,
                    (
                        "No ABC enhancer–gene prediction directly overlapped any "
                        "of the six prioritised variant positions."
                        if exact_count == 0
                        else f"{exact_count} variant–ABC-link overlaps occurred "
                        "at the prioritised variant positions."
                    ),
                )
                add_fact(
                    facts,
                    "Chromatin interaction results",
                    "Variant-link overlaps within 5 kb",
                    nearby_count,
                    abc_variant_path,
                    (
                        "No ABC enhancer–gene prediction occurred within 5 kb "
                        "of any prioritised variant."
                        if nearby_count == 0
                        else f"{nearby_count} variant–ABC-link overlaps occurred "
                        "within 5 kb of the prioritised variants."
                    ),
                )

    # Manual NeuN+ Hi-C review
    hic_path = files["hic_review"]
    if not hic_path.is_file():
        record_missing(
            results,
            issues,
            expectations,
            "hic",
            "Adult neuronal Hi-C manual review",
            hic_path,
        )
    else:
        hic = read_table(hic_path, dtype=str).fillna("")
        required = {
            "Dataset",
            "Accession",
            "Assembly",
            "Coordinates_reviewed",
            "Displayed_resolution",
            "Loop_track_enabled",
            "ETNK1_promoter_contact",
            "Assessment",
            "Reviewer",
            "Review_date",
            "Evidence_file",
            "Review_status",
        }
        structure_valid = required.issubset(hic.columns)
        complete = False
        if structure_valid:
            contact = hic["ETNK1_promoter_contact"].str.strip().str.lower()
            complete = (
                set(hic["Dataset"]) == EXPECTED_HIC_DATASETS
                and len(hic) == 4
                and hic["Review_status"].str.upper().eq("COMPLETE").all()
                and hic["Reviewer"].str.strip().ne("").all()
                and hic["Review_date"].str.strip().ne("").all()
                and hic["Assessment"].str.strip().ne("").all()
                and hic["Evidence_file"].str.strip().ne("").all()
                and hic["Loop_track_enabled"]
                .str.strip()
                .str.lower()
                .eq("yes")
                .all()
                and contact.isin({"yes", "no"}).all()
            )

        status = (
            "PASS"
            if complete
            else ("FAIL" if "hic" in expectations else "MANUAL")
        )
        add_result(
            results,
            "Adult neuronal Hi-C manual review",
            "Complete evidence-backed review",
            "Yes" if complete else "No",
            hic_path,
            status,
        )
        if complete:
            contact_count = int(
                hic["ETNK1_promoter_contact"]
                .str.strip()
                .str.lower()
                .eq("yes")
                .sum()
            )
            add_fact(
                facts,
                "Chromatin interaction results",
                "NeuN+ maps with ETNK1 promoter contact",
                contact_count,
                hic_path,
                (
                    "No loop linking the associated interval to the ETNK1 "
                    "promoter was recorded across the four reviewed NeuN+ donor "
                    "maps."
                    if contact_count == 0
                    else f"{contact_count} of four reviewed NeuN+ donor maps "
                    "recorded a loop linking the associated interval to the "
                    "ETNK1 promoter."
                ),
            )
        else:
            add_issue(
                issues,
                "HIGH" if "hic" in expectations else "MEDIUM",
                "Adult neuronal Hi-C manual review",
                "The review is missing required metadata/evidence, contains "
                "PENDING rows, or does not cover exactly H1-H4.",
                hic_path,
                "Complete the form only after genuine browser review and retain "
                "the cited evidence files.",
            )

    # Methods and parameter audit of the code included in this archive.
    script_checks = [
        (
            "Colocalisation script",
            code_root / "scripts/03_coloc_generic.R",
            [
                r"p1.*else 1e-4",
                r"p2.*else 1e-4",
                r"p12.*else 1e-5",
                r"coloc\.abf",
            ],
        ),
        (
            "ABC extraction script",
            code_root / "scripts/09_extract_abc_links.py",
            [r"default=5_000", r"default=250_000", r"N_regional_ABC_links"],
        ),
        (
            "PsychENCODE exact lookup",
            code_root / "scripts/08_psychencode_lookup.py",
            [r"Refusing an inexact text search", r"exact_iso_mask"],
        ),
    ]
    for analysis, path, patterns in script_checks:
        if not path.is_file():
            methods.append(
                {
                    "Analysis": analysis,
                    "Script": str(path),
                    "Parameter_or_signature": "",
                    "Status": "MISSING",
                }
            )
            continue
        text = path.read_text(errors="replace")
        for pattern in patterns:
            match = re.search(pattern, text, re.MULTILINE)
            methods.append(
                {
                    "Analysis": analysis,
                    "Script": str(path),
                    "Parameter_or_signature": (
                        match.group(0) if match else pattern
                    ),
                    "Status": "FOUND" if match else "MISSING",
                }
            )

    methods.extend(
        [
            {
                "Analysis": "Verification environment",
                "Script": sys.executable,
                "Parameter_or_signature": f"Python {platform.python_version()}",
                "Status": "FOUND",
            },
            {
                "Analysis": "Verification environment",
                "Script": sys.executable,
                "Parameter_or_signature": f"pandas {pd.__version__}",
                "Status": "FOUND",
            },
        ]
    )

    provenance = [
        {
            "Analysis": "Regional molecular QTL lookup",
            "Script": "scripts/02_regional_qtl_summary.py",
            "Primary_output": str(files["qtl_master"]),
            "Verification": "Required columns and P-value thresholds",
        },
        {
            "Analysis": "Bayesian colocalisation",
            "Script": "scripts/03_coloc_generic.R",
            "Primary_output": str(files["coloc_summary"]),
            "Verification": "Posterior range/sum and configurable PP.H4 threshold",
        },
        {
            "Analysis": "ENCODE cCRE overlap",
            "Script": "scripts/04_encode_ccre_overlap.sh",
            "Primary_output": str(files["ccre_all"]),
            "Verification": "Six-variant set and positive overlap length",
        },
        {
            "Analysis": "Brain ChromHMM",
            "Script": "scripts/05_brain_chromhmm.sh; "
            "scripts/06_summarise_chromhmm.py",
            "Primary_output": str(files["chromhmm_long"]),
            "Verification": "Complete 6×8 grid",
        },
        {
            "Analysis": "AlphaGenome",
            "Script": "scripts/07_run_alphagenome.sh",
            "Primary_output": (
                str(files.get("alpha_integrated_updated", "not configured"))
            ),
            "Verification": "Exact six-variant Integrated_summary",
        },
        {
            "Analysis": "PsychENCODE QTL",
            "Script": "scripts/08_psychencode_lookup.py",
            "Primary_output": str(files["psych_eqtl"]),
            "Verification": "Header-aware exact identifier/coordinate lookup",
        },
        {
            "Analysis": "ABC enhancer-gene",
            "Script": "scripts/09_extract_abc_links.py",
            "Primary_output": str(files["abc_variants"]),
            "Verification": "Regional and variant-level conclusions separated",
        },
        {
            "Analysis": "Adult neuronal Hi-C",
            "Script": "Manual review; blank form from "
            "scripts/10_make_hic_manual_review_template.py",
            "Primary_output": str(files["hic_review"]),
            "Verification": "Requires COMPLETE metadata and evidence for H1-H4",
        },
    ]

    result_frame = pd.DataFrame(results, columns=RESULT_COLUMNS)
    issue_frame = pd.DataFrame(issues, columns=ISSUE_COLUMNS)
    fact_frame = pd.DataFrame(facts, columns=FACT_COLUMNS)
    method_frame = pd.DataFrame(methods, columns=METHOD_COLUMNS)
    provenance_frame = pd.DataFrame(provenance)

    result_frame.to_csv(summary_path, sep="\t", index=False)
    issue_frame.to_csv(issues_path, sep="\t", index=False)
    fact_frame.to_csv(facts_path, sep="\t", index=False)
    method_frame.to_csv(methods_path, sep="\t", index=False)
    provenance_frame.to_csv(provenance_path, sep="\t", index=False)

    report_lines = [
        "CHR12 POST-GWAS VERIFICATION AND PROVENANCE REPORT",
        "=" * 72,
        f"Project root: {root}",
        f"Code root: {code_root}",
        f"Expected analyses: {', '.join(sorted(expectations)) or 'none specified'}",
        f"Coloc strong-support threshold: PP.H4 >= "
        f"{args.coloc_strong_threshold:.2f}",
        "",
        "PASS = present and structurally validated.",
        "FAIL = required output missing or validation failed.",
        "SKIP = output not present and not declared as required.",
        "MANUAL = manual evidence remains incomplete.",
        "",
    ]
    for analysis, subset in result_frame.groupby("Analysis", sort=False):
        report_lines.extend([analysis, "-" * len(analysis)])
        for _, row in subset.iterrows():
            report_lines.append(
                f"[{row['Status']}] {row['Metric']}: {row['Value']}"
            )
            report_lines.append(f"    Source: {row['Source']}")
            if row["Notes"]:
                report_lines.append(f"    Note: {row['Notes']}")
        report_lines.append("")

    report_lines.extend(["Verified manuscript facts", "-" * 25])
    if fact_frame.empty:
        report_lines.append("None.")
    else:
        for _, row in fact_frame.iterrows():
            report_lines.append(f"- {row['Manuscript_safe_wording']}")
            report_lines.append(f"  Source: {row['Source']}")

    report_lines.extend(["", "Issues requiring review", "-" * 23])
    if issue_frame.empty:
        report_lines.append("None.")
    else:
        for _, row in issue_frame.iterrows():
            report_lines.append(
                f"[{row['Severity']}] {row['Analysis']}: {row['Issue']}"
            )
            report_lines.append(f"    Action: {row['Recommended_action']}")
            report_lines.append(f"    Source: {row['Source']}")
    report_path.write_text("\n".join(report_lines) + "\n")

    json_path.write_text(
        json.dumps(
            {
                "project_root": str(root),
                "code_root": str(code_root),
                "expected_analyses": sorted(expectations),
                "coloc_strong_threshold": args.coloc_strong_threshold,
                "verification": results,
                "verified_manuscript_facts": facts,
                "issues": issues,
                "methods_parameters_audit": methods,
                "provenance": provenance,
            },
            indent=2,
            default=str,
        )
        + "\n"
    )

    print("Verification completed. Saved:")
    for path in [
        output_manifest,
        code_manifest,
        summary_path,
        provenance_path,
        report_path,
        json_path,
        issues_path,
        methods_path,
        facts_path,
    ]:
        print(path)

    critical_status = result_frame["Status"].eq("FAIL").any()
    high_issue = issue_frame["Severity"].eq("HIGH").any()
    if args.strict and (critical_status or high_issue):
        print("Strict verification failed.", file=sys.stderr)
        raise SystemExit(1)


if __name__ == "__main__":
    main()
