#!/usr/bin/env python3
"""Apply the recorded manuscript QC rule and prohibit posterior fitting."""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path
import os
LOCUS = os.environ.get("LOCUS_LABEL", "chr12")
TITLE = os.environ.get("LOCUS_TITLE", "Chromosome 12")


def read_metrics(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {
            "ld_source",
            "estimate_s_rss",
            "lead_abs_z_std_diff",
            "kriging_flags",
            "maximum_logLR",
        }
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise SystemExit(f"Unexpected metrics schema: {path}")
        return list(reader)


def finite(value: str, label: str) -> float:
    result = float(value)
    if not math.isfinite(result):
        raise SystemExit(f"Non-finite {label}: {value!r}")
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--exact-metrics", required=True, type=Path)
    parser.add_argument("--reference-metrics", type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--summary-output", required=True, type=Path)
    parser.add_argument("--max-s", required=True, type=float)
    parser.add_argument("--max-lead-z-diff", required=True, type=float)
    args = parser.parse_args()

    rows = read_metrics(args.exact_metrics)
    if args.reference_metrics and args.reference_metrics.is_file():
        rows.extend(read_metrics(args.reference_metrics))

    required_exact = {
        "exact_sample_raw",
        "exact_sample_covariate_residualised",
    }
    found_exact = {row["ld_source"] for row in rows}
    missing_exact = required_exact - found_exact
    if missing_exact:
        raise SystemExit(
            "Missing exact-sample metric rows: " + ", ".join(missing_exact)
        )

    failures: list[str] = []
    annotated: list[dict[str, str]] = []
    for row in rows:
        s_value = finite(row["estimate_s_rss"], "estimate_s_rss")
        lead_diff = finite(
            row["lead_abs_z_std_diff"], "lead_abs_z_std_diff"
        )
        s_pass = s_value <= args.max_s
        lead_pass = lead_diff <= args.max_lead_z_diff
        annotated.append(
            {
                **row,
                "s_threshold": f"{args.max_s:.8g}",
                "lead_z_diff_threshold": f"{args.max_lead_z_diff:.8g}",
                "s_check": "PASS" if s_pass else "FAIL",
                "lead_z_diff_check": "PASS" if lead_pass else "FAIL",
            }
        )
        if not s_pass:
            failures.append(
                f"{row['ld_source']}: estimate_s_rss={s_value:.6g} "
                f"exceeds {args.max_s:.6g}"
            )
        if not lead_pass:
            failures.append(
                f"{row['ld_source']}: lead |z_std_diff|={lead_diff:.6g} "
                f"exceeds {args.max_lead_z_diff:.6g}"
            )

    args.summary_output.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = list(annotated[0].keys())
    with args.summary_output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(annotated)

    if failures:
        decision = (
            "STOP: do not report SuSiE/FINEMAP PIPs or credible sets "
            f"for the {TITLE} locus"
        )
    else:
        decision = (
            "REVIEW: numerical thresholds passed, but expert diagnostic-plot "
            "review is still required before posterior modelling"
        )

    report = [
        f"{TITLE} fine-mapping QC decision",
        "",
        decision,
        "",
        "Recorded manuscript decision thresholds:",
        f"- estimate_s_rss <= {args.max_s:.6g}",
        f"- lead absolute kriging z_std_diff <= {args.max_lead_z_diff:.6g}",
        "",
        "Threshold failures:",
    ]
    report.extend(f"- {failure}" for failure in failures)
    if not failures:
        report.append("- None")
    report.extend(
        [
            "",
            "Interpretation:",
            (
                "This decision concerns ordinary LD-based statistical "
                f"fine-mapping of the {TITLE} locus using the supplied "
                "SAIGE regional summary statistics."
            ),
            (
                "It does not invalidate the association, the CAT-PD WGS "
                "reference panel, conditional analyses, or functional "
                "follow-up."
            ),
            (
                "run_all.sh fits SuSiE-RSS (step 9) only when "
                "the decision is REVIEW; results must not be reported until "
                "the kriging diagnostic plots have been reviewed."
            ),
        ]
    )
    args.output.write_text("\n".join(report) + "\n", encoding="utf-8")
    print("\n".join(report))


if __name__ == "__main__":
    main()
