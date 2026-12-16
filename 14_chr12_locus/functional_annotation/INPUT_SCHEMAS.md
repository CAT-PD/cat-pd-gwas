# Input schemas and coordinate conventions

## QTL manifest

Copy `config/qtl_manifest.example.tsv` to `config/qtl_manifest.tsv`.

Required columns:

| Column | Meaning |
|---|---|
| `dataset` | Dataset/release label |
| `qtl_type` | eQTL, sQTL, isoQTL, or other declared type |
| `tissue` | Tissue or cell type |
| `file` | Exact input table path |
| `chr_col` | Chromosome-column name |
| `pos_col` | 1-based position-column name |
| `variant_col` | Variant-identifier column |
| `p_col` | QTL P-value column |

Provide either `gene` for a single-gene file or `gene_col` for a table with a
gene column. Optional `beta_col`, `se_col`, `ref_col`, and `alt_col` fields may
be blank. `assembly` must match `QTL_ASSEMBLY`.

## Colocalisation manifest

Copy `config/coloc_manifest.example.tsv` to
`config/coloc_manifest.tsv`.

Each row defines one GWAS–QTL comparison. `g_varbeta` and `q_varbeta` must name
columns containing the **variance of the beta**, not its standard error. If
only standard errors are available, square them in a documented preprocessing
step. `g_maf` and `q_maf` must contain minor-allele frequencies in `(0, 0.5]`.

GWAS and QTL variant identifiers must use the same genome build and identifier
system. Duplicate SNP identifiers are rejected. The script merges exact SNP
identifiers and requires at least 50 complete overlapping variants.

`gwas_n`, `qtl_n`, and `case_fraction` may be blank when not required by the
chosen coloc input specification. The case fraction must be between zero and
one when supplied.

The archived priors are:

- `p1=1×10⁻⁴`
- `p2=1×10⁻⁴`
- `p12=1×10⁻⁵`

The publication audit uses a prespecified strong-support threshold of
`PP.H4 ≥ 0.80`, configurable through
`COLOC_PP_H4_STRONG_THRESHOLD`.

The manifest-driven implementation is the reusable `coloc-generic` target.
The manuscript analysis uses the exact script
`scripts/qtl_publication/run_chr12_coloc_exact.R`. It expects these files
under `QTL_DIR`:

- `chr12_GWAS_for_QTL.tsv`;
- `GTEx_v8/results/GTEx_brain_chr12_eQTL_labelled.tsv`;
- `eQTL_Catalogue/brain_sQTL/regional/BrainSeq_brain_QTD000055.chr12.tsv`;
- `eQTL_Catalogue/brain_sQTL/regional/CommonMind_DLPFC_naive_QTD000079.chr12.tsv`.

The exact GWAS input requires `CHR`, `POS`, `EA`, `OA`, `GWAS_BETA`,
`GWAS_SE`, `GWAS_P`, `VARIANT_ID`, `RSID`, `EAF`, and `N`. The GTEx table and
headerless 19-column eQTL Catalogue formats are validated in the script.

### Effect-allele convention (required)

`EA` is the effect allele and MUST correspond to native SAIGE `Allele2`, the
genomic ALT allele. `OA` is the other allele, native SAIGE `Allele1` (REF).
`GWAS_BETA` and `EAF` refer to `EA`.



Do not hand-build this file. Generate it with:

    bash run_pipeline.sh prepare-saige-inputs

Stage 00 enforces the convention with a hard anchor check on the lead variant
and aborts if the allele labels are inconsistent:

    rs78334131   effect_allele C   other_allele T
                 beta 0.50327      EAF 0.0640963

If you must supply the file yourself, verify that anchor first.

## Regional GWAS plots

`SUMSTATS_EXTRACT_DIR` contains one table per analysis method named
`METHOD_chr12_22000000_23500000.tsv`. The plotting scripts require at least
`base_pair_location`, `p_value`, and `rs_id`.

The CAT-PD LD plot additionally requires `LD_PLOT_INPUT` with `variant_id` and
`r2`. The recorded PLINK analysis used lead variant
`chr12:23030103:T:C`, `--r2`, `--ld-window 99999`,
`--ld-window-kb 1000`, and `--ld-window-r2 0`.

## PsychENCODE

The cis-eQTL parser expects the 14-column, headerless
`Full_hg19_cis-eQTL.txt.gz` structure encoded in the script. Matching is exact
by hg19 chromosome/position or rsID.

The isoQTL file must have an exact variant-ID column or a recognised
chromosome/position pair. The script deliberately refuses arbitrary
whole-row regular-expression searches.

## ABC predictions

The ABC table must contain `chr`, `start`, `end`, and `TargetGene`. Coordinates
are treated as hg19 0-based, half-open enhancer intervals. Three distinct
outputs are produced:

- all predictions overlapping the prespecified high-LD interval;
- one region-level count;
- variant-level exact and ±5 kb counts.

Region-level and variant-level absence statements are not interchangeable.

## AlphaGenome

`ALPHAGENOME_VARIANTS` must use the format parsed by the original
`ag_common.read_variants` helper. The exact five batch scripts are deposited,
but `ag_common.py` was absent from the source collection. Point
`ALPHAGENOME_COMMON_DIR` to the directory containing the exact helper.

Record the AlphaGenome package/model release and the provenance of
`ag_common.py`. `ALPHAGENOME_GTF` is the exact GENCODE GTF used by the splice
analysis. Never deposit the API-key file.
