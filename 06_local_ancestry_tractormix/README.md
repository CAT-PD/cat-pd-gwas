# Local ancestry tractormix

Local-ancestry-aware association testing with TRACTOR-Mix (conditional on local-ancestry haplotype counts; dense genetic relationship matrix), quality checks, and local-ancestry sensitivity analyses, in 5907 unrelated participants with local-ancestry calls. Ancestry-specific dosages are tested for East Asian, Ashkenazi Jewish, European and South Asian tracts.

| Step | Script | What it does | Output |
|---|---|---|---|
| 0 | `00_fit_null_model.R` | Logistic mixed null model (GMMAT): sex, age, PC1-10, genetic relationship matrix | `TRACTORMIX_conditional/Model_Null.rds` |
| 1 | `01_tractormix_conditional.sh` | **Primary analysis**: `TractorMix.score_cond`, adjusted for local-ancestry haplotype counts | `TRACTORMIX_conditional/tractormix_cond_chr*.tsv` |
| 2 | `02_tractormix_unconditional.sh` | Sensitivity analysis: `TractorMix.score`, same model without haplotype counts | `TRACTORMIX_unconditional/tractormix_uncond_chr*.tsv` |
| 3 | `03_qc.R cond` / `03_qc.R uncond` | Completeness, lambda per test, genome-wide significant loci, lead variants vs SAIGE | `<run folder>/qc/` |
| 4 | `04_summary_statistics.R cond` / `uncond` | GWAS Catalog-style joint and per-ancestry files (both models deposited) | `CATPD_TRACTORMIX_{cond,uncond}_*.GWASCatalog.tsv.gz` |
| 5 | `05_local_ancestry_sensitivity.R` | Lead variants: merged West Eurasian tract; high-confidence local ancestry (posterior >= 0.8 / 0.9) | `TRACTORMIX_la_sensitivity/` |
| 6 | `06_manhattan_qq.R` | Manhattan and QQ plots | figures |

`helper_safe_chunk.R` is called automatically by step 1 for any chunk in which a single variant makes the model singular; it isolates and skips such variants (none occurred in the primary analysis).

No participant-level data are included. Paths are placeholders (`/path/to/...`); set them for your environment (copy `config.example.sh` to `config.sh`).
