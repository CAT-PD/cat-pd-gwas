# Unit tests for the workflow (python -m unittest discover tests): fixed variant inputs,
# portability, recorded LD parameters, AlphaGenome top-peak selection, QTL, PsychENCODE and ABC
# look-ups, the manual Hi-C review checks and the output verifier.
from __future__ import annotations

import os
from pathlib import Path
import subprocess
import tempfile
import unittest

import pandas as pd


PACKAGE = Path(__file__).resolve().parents[1]


def run_command(
    command: list[str], *, env: dict[str, str] | None = None
) -> subprocess.CompletedProcess[str]:
    merged_env = os.environ.copy()
    if env:
        merged_env.update(env)
    return subprocess.run(
        command,
        check=True,
        text=True,
        capture_output=True,
        cwd=PACKAGE,
        env=merged_env,
    )


class WorkflowTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temp_dir = tempfile.TemporaryDirectory()
        self.root = Path(self.temp_dir.name)
        self.output = self.root / "output"
        run_command(
            ["bash", str(PACKAGE / "scripts/01_make_variant_inputs.sh")],
            env={"OUTPUT_ROOT": str(self.output)},
        )

    def tearDown(self) -> None:
        self.temp_dir.cleanup()

    @property
    def functional_dir(self) -> Path:
        return self.output / "12_functional_annotation"

    @property
    def chromatin_dir(self) -> Path:
        return self.output / "13_chromatin_interaction"

    def test_fixed_variant_inputs(self) -> None:
        variants = pd.read_csv(
            self.functional_dir / "chr12_six_variants_GRCh38.tsv", sep="\t"
        )
        self.assertEqual(len(variants), 6)
        self.assertEqual(
            set(variants["rsid"]),
            {
                "rs7316156",
                "rs80184703",
                "rs75354144",
                "rs10842093",
                "rs78334131",
                "rs10743448",
            },
        )

    def test_submission_scope_and_portability(self) -> None:
        required = [
            "scripts/regional_plots/plot_SAIGE_chr12_CATPD_LD_locuszoom.R",
            "scripts/qtl_publication/run_chr12_coloc_exact.R",
            "scripts/qtl_publication/make_supplementary_figure.py",
            "scripts/qtl_publication/make_supplementary_table.py",
            "scripts/alphagenome/dnase_two_tracks_batch.py",
            "scripts/alphagenome/atac_two_tracks_batch.py",
            "scripts/alphagenome/rnaseq_two_tracks_batch.py",
            "scripts/alphagenome/junction_events_two_tracks_batch.py",
            "scripts/alphagenome/chip_tf_two_tracks_batch.py",
            (
                "scripts/functional_publication/"
                "make_chr12_integrated_supplementary_outputs.py"
            ),
        ]
        for relative in required:
            self.assertTrue((PACKAGE / relative).is_file(), relative)

        executable_suffixes = {".py", ".R", ".sh"}
        executable_files = [
            path
            for path in PACKAGE.rglob("*")
            if (
                path.is_file()
                and path.suffix in executable_suffixes
                and "tests" not in path.parts
            )
        ]
        text = "\n".join(
            path.read_text(errors="replace") for path in executable_files
        )
        self.assertNotIn("/path/to/", text)
        self.assertNotIn("/path/to/", text)
        for excluded in (
            "05_clumping",
            "06_conditional",
            "07_cojo",
            "08_conditional",
            "08_finemap",
            "10_finemapping",
        ):
            self.assertNotIn(excluded, text)

    def test_recorded_ld_parameters_are_preserved(self) -> None:
        wrapper = (
            PACKAGE
            / "scripts/regional_plots/make_CATPD_LD_for_plot.sh"
        ).read_text()
        for parameter in (
            "--ld-snp chr12:23030103:T:C",
            "--ld-window 99999",
            "--ld-window-kb 1000",
            "--ld-window-r2 0",
        ):
            self.assertIn(parameter, wrapper)

    def test_missing_alphagenome_helper_is_not_concealed(self) -> None:
        self.assertFalse(
            (PACKAGE / "scripts/alphagenome/ag_common.py").exists()
        )
        limitations = (PACKAGE / "KNOWN_LIMITATIONS.md").read_text()
        self.assertIn("ag_common.py", limitations)

    def test_alphagenome_top_peak_selection_is_deterministic(self) -> None:
        alpha = self.root / "alpha"
        alpha.mkdir()

        common = {
            "chrom": ["chr12", "chr12"],
            "pos": [23_030_103, 23_030_103],
            "ref": ["T", "T"],
            "alt": ["C", "C"],
            "peak_origin": ["REF", "REF"],
            "peak_start": [23_000_000, 23_010_000],
            "peak_end": [23_000_100, 23_010_100],
            "peak_summit_bp": [23_000_050, 23_010_050],
            "delta_auc": [0.1, -0.2],
            "rel_delta_auc": [0.01, -0.03],
            "lfc_auc": [0.02, -0.04],
        }
        for path, track_column, track_name in (
            (
                "CHR12_PD_dnase_astrocyte.csv",
                "track_label",
                "ENCODE_Astrocyte_DNase",
            ),
            (
                "CHR12_PD_dnase_putamen.csv",
                "track_label",
                "ENCODE_Putamen_DNase",
            ),
            (
                "CHR12_PD_atac_motorNeuron.csv",
                "track",
                "ENCODE_MotorNeuron_ATAC",
            ),
            (
                "CHR12_PD_atac_sciaticNerve.csv",
                "track",
                "ENCODE_SciaticNerve_ATAC",
            ),
        ):
            frame = pd.DataFrame(common)
            frame[track_column] = track_name
            frame.to_csv(alpha / path, index=False)

        run_command(
            [
                "python3",
                str(
                    PACKAGE
                    / "scripts/alphagenome/prepare_integration_inputs.py"
                ),
                "--output-dir",
                str(alpha),
            ]
        )
        top = pd.read_csv(
            alpha / "CHR12_PD_dnase_top_peak_per_variant_track.tsv",
            sep="\t",
        )
        self.assertEqual(len(top), 2)
        self.assertTrue(top["rel_delta_auc"].eq(-0.03).all())
        self.assertTrue(top["RSID"].eq("rs78334131").all())

    def test_qtl_summary_handles_region_and_static_gene(self) -> None:
        qtl = self.root / "qtl.tsv"
        pd.DataFrame(
            {
                "chromosome": ["12", "12"],
                "position": [23_030_103, 30_000_000],
                "variant": ["rs78334131", "outside"],
                "pvalue": [1e-9, 1e-12],
                "beta": [0.2, 0.3],
                "se": [0.05, 0.05],
            }
        ).to_csv(qtl, sep="\t", index=False)
        manifest = self.root / "qtl_manifest.tsv"
        pd.DataFrame(
            [
                {
                    "dataset": "TEST",
                    "qtl_type": "eQTL",
                    "tissue": "brain",
                    "gene": "ETNK1",
                    "gene_col": "",
                    "assembly": "GRCh38",
                    "file": str(qtl),
                    "chr_col": "chromosome",
                    "pos_col": "position",
                    "variant_col": "variant",
                    "p_col": "pvalue",
                    "beta_col": "beta",
                    "se_col": "se",
                    "ref_col": "",
                    "alt_col": "",
                }
            ]
        ).to_csv(manifest, sep="\t", index=False)
        output = self.root / "qtl_summary.tsv"
        run_command(
            [
                "python3",
                str(PACKAGE / "scripts/02_regional_qtl_summary.py"),
                "--manifest",
                str(manifest),
                "--output",
                str(output),
                "--chrom",
                "chr12",
                "--start",
                "22000000",
                "--end",
                "23500000",
                "--assembly",
                "GRCh38",
            ]
        )
        result = pd.read_csv(output, sep="\t")
        self.assertEqual(len(result), 1)
        self.assertEqual(result.loc[0, "GENE_SYMBOL"], "ETNK1")

    def test_psychencode_matching_is_exact_and_header_aware(self) -> None:
        cis = self.root / "cis.txt"
        cis_rows = [
            [
                "ENSG00000139163.1",
                "chr12",
                "23000000",
                "23000000",
                "+",
                "10",
                "0",
                "rs78334131",
                "chr12",
                "23183037",
                "23183037",
                "1e-6",
                "0.2",
                "1",
            ],
            [
                "ENSG00000000001.1",
                "chr12",
                "23000000",
                "23000000",
                "+",
                "10",
                "0",
                "rs999999",
                "chr12",
                "24000000",
                "24000000",
                "1e-8",
                "0.3",
                "0",
            ],
        ]
        pd.DataFrame(cis_rows).to_csv(
            cis, sep=" ", index=False, header=False
        )
        iso = self.root / "iso.tsv"
        pd.DataFrame(
            {
                "SNP_id": ["rs78334131", "rs999999"],
                "SNP_chr": ["chr12", "chr12"],
                "SNP_start": ["23183037", "24000000"],
                "note": ["exact", "text mentions 23183037 but is not a match"],
            }
        ).to_csv(iso, sep="\t", index=False)
        out_dir = self.chromatin_dir / "results"
        run_command(
            [
                "python3",
                str(PACKAGE / "scripts/08_psychencode_lookup.py"),
                "--variants-bed",
                str(
                    self.functional_dir
                    / "chr12_six_variants_hg19_verified.bed"
                ),
                "--cis-eqtl",
                str(cis),
                "--isoqtl",
                str(iso),
                "--out-dir",
                str(out_dir),
            ]
        )
        cis_result = pd.read_csv(
            out_dir / "PsychENCODE_six_variants_cis_eQTL.tsv", sep="\t"
        )
        iso_result = pd.read_csv(
            out_dir / "PsychENCODE_six_variants_isoQTL.tsv", sep="\t"
        )
        self.assertEqual(len(cis_result), 1)
        self.assertEqual(len(iso_result), 1)
        self.assertEqual(cis_result.loc[0, "SNP_id"], "rs78334131")
        self.assertEqual(iso_result.loc[0, "SNP_id"], "rs78334131")

    def test_abc_region_and_exact_variant_counts_are_separate(self) -> None:
        abc = self.root / "abc.tsv"
        pd.DataFrame(
            {
                "chr": ["chr12", "chr12", "chr12"],
                "start": [23160000, 23183036, 25000000],
                "end": [23160100, 23183040, 25000100],
                "TargetGene": ["GENE1", "ETNK1", "OUTSIDE"],
            }
        ).to_csv(abc, sep="\t", index=False)
        out_dir = self.chromatin_dir / "results/ABC"
        run_command(
            [
                "python3",
                str(PACKAGE / "scripts/09_extract_abc_links.py"),
                "--abc",
                str(abc),
                "--variants-bed",
                str(
                    self.functional_dir
                    / "chr12_six_variants_hg19_verified.bed"
                ),
                "--interval-bed",
                str(
                    self.chromatin_dir
                    / "inputs/chr12_highLD_interval_hg19.bed"
                ),
                "--out-dir",
                str(out_dir),
            ]
        )
        region = pd.read_csv(
            out_dir / "chr12_PD_highLD_interval_ABC_region_summary.tsv",
            sep="\t",
        )
        variants = pd.read_csv(
            out_dir / "chr12_PD_highLD_interval_ABC_variant_summary.tsv",
            sep="\t",
        )
        self.assertEqual(region.loc[0, "N_regional_ABC_links"], 2)
        self.assertEqual(variants["N_exact_ABC_links"].sum(), 1)

    def test_hic_template_cannot_certify_a_negative_result(self) -> None:
        output = self.root / "hic.tsv"
        run_command(
            [
                "python3",
                str(PACKAGE / "scripts/10_make_hic_manual_review_template.py"),
                "--output",
                str(output),
            ]
        )
        review = pd.read_csv(output, sep="\t", keep_default_na=False)
        self.assertTrue(review["Review_status"].eq("PENDING").all())
        self.assertTrue(review["ETNK1_promoter_contact"].eq("").all())
        self.assertTrue(review["Assessment"].eq("").all())

    def test_strict_audit_rejects_pending_hic_review(self) -> None:
        review_path = (
            self.chromatin_dir
            / "results/3DGenomeBrowser_NeuNplus_manual_review.tsv"
        )
        run_command(
            [
                "python3",
                str(PACKAGE / "scripts/10_make_hic_manual_review_template.py"),
                "--output",
                str(review_path),
            ]
        )
        audit = self.output / "hic_audit"
        completed = subprocess.run(
            [
                "python3",
                str(PACKAGE / "scripts/11_verify_outputs.py"),
                "--root",
                str(self.output),
                "--code-root",
                str(PACKAGE),
                "--out-dir",
                str(audit),
                "--expect",
                "hic",
                "--strict",
            ],
            check=False,
            text=True,
            capture_output=True,
            cwd=PACKAGE,
        )
        self.assertEqual(completed.returncode, 1)
        facts = pd.read_csv(
            audit / "chr12_verified_manuscript_facts.tsv", sep="\t"
        )
        if not facts.empty:
            self.assertFalse(
                facts["Verified_fact"]
                .astype(str)
                .str.contains("NeuN", case=False)
                .any()
            )

    def test_verifier_uses_observed_coloc_posterior(self) -> None:
        coloc_dir = self.output / "QTL_lookup/coloc_results"
        coloc_dir.mkdir(parents=True)
        pd.DataFrame(
            [
                {
                    "ANALYSIS": "TEST",
                    "N_OVERLAP": 100,
                    "PP_H0": 0.01,
                    "PP_H1": 0.02,
                    "PP_H2": 0.02,
                    "PP_H3": 0.05,
                    "PP_H4": 0.90,
                }
            ]
        ).to_csv(
            coloc_dir / "chr12_coloc_summary.tsv", sep="\t", index=False
        )
        audit = self.output / "validation_audit"
        run_command(
            [
                "python3",
                str(PACKAGE / "scripts/11_verify_outputs.py"),
                "--root",
                str(self.output),
                "--code-root",
                str(PACKAGE),
                "--out-dir",
                str(audit),
                "--expect",
                "coloc",
                "--strict",
            ]
        )
        facts = pd.read_csv(
            audit / "chr12_verified_manuscript_facts.tsv", sep="\t"
        )
        wording = " ".join(facts["Manuscript_safe_wording"].astype(str))
        self.assertIn("strong support for colocalisation", wording)
        self.assertNotIn("No comparison met", wording)


if __name__ == "__main__":
    unittest.main()
