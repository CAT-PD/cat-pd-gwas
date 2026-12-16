# CAT-PD genome-wide association study: analysis code

`GP2 ❤️ Open Science 😍`

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT) [![DOI](https://zenodo.org/badge/DOI/nnnnn/zenodo.nnnnn.svg)](https://doi.org/nnnnn/zenodo.nnnnn)

**Last updated:** December 2026

## Summary

This is the online repository for the manuscript titled **"Parkinson’s disease at the crossroads of East and West: a biobank and genome-wide association study in Central Asia and the Transcaucasus"**. This study focuses on the genome-wide association study of Parkinson's disease in the Central Asia–Transcaucasia Parkinson's Disease (CAT-PD) cohort.


## Data statement
Data used in the preparation of this article were obtained from the Global Parkinson’s Genetics Program (GP2; https://gp2.org).

All GP2 data are hosted in collaboration with the Accelerating Medicines Partnership in Parkinson’s disease, and are available via application on the website (https://amp-pd.org/register-for-amp-pd). For up-to-date information on GP2 data acquisition, access, and policies, visit https://gp2.org/. Tier 1 data can be accessed by completing a form on the Accelerating Medicines Partnership in Parkinson’s Disease (AMP®-PD) website (https://amp-pd.org/register-for-amp-pd). Tier 2 data access requires approval and a Data Use Agreement signed by your institution.

In this analysis we used Tier 2 GP2 Release 12 data (https://doi.org/10.5281/zenodo.20932193).

### Helpful Links

- [GP2 Website](https://gp2.org/)
  - [GP2 Cohort Dashboard](https://gp2.org/cohort-dashboard-advanced/)
- [Introduction to GP2](https://movementdisorders.onlinelibrary.wiley.com/doi/10.1002/mds.28494)
  - [Other GP2 Manuscripts (PubMed)](https://pubmed.ncbi.nlm.nih.gov/?term=%22global+parkinson%27s+genetics+program%22)

## Citation
*(pending publication)*


## Repository Orientation
- The following is a directory-only listing

<pre> THIS_REPO/ 
├── 00_quality_control
├── 01_ancestry_inference
├── 02_saige_gwas
├── 03_att_gwas
├── 04_stratified_gwas
├── 05_meta_analysis
├── 06_local_ancestry_tractormix
├── 07_summary_statistics
├── 08_ld_reference_panel
├── 09_conditional_analyses
│   ├── cojo
│   ├── individual_level_chr12
│   └── individual_level_SNCA
├── 10_finemapping
│   ├── chr12
│   │   └── scripts
│   └── snca
│       └── scripts
├── 11_cross_method_comparison
├── 12_concordance_published_loci
├── 13_polygenic_risk_scores
│   └── prs_plots
├── 14_chr12_locus
│   ├── european_lookup
│   ├── functional_annotation
│   │   ├── scripts
│   │   │   ├── alphagenome
│   │   │   ├── functional_publication
│   │   │   ├── hic
│   │   │   ├── qtl_publication
│   │   │   └── regional_plots
│   │   └── tests
│   ├── tagged_variant_search
│   │   └── code
│   └── technical_validation
│       └── code
├── 15_suggestive_signals
├── 16_sensitivity_analyses
└── 17_figures

</pre>

## Analysis Notebooks
### Languages: Python, bash, and R
| Folder | Analysis |
|---|---|
| `00_quality_control/` | Genotype quality control |
| `01_ancestry_inference/` | Global and local ancestry |
| `02_saige_gwas/` | Full-cohort mixed-model GWAS with SAIGE 1.5.0.2 |
| `03_att_gwas/` | Cochran–Armitage trend test with admix-kit 0.1.1 |
| `04_stratified_gwas/` | Logistic regression (PLINK 2) within the Central Asian, Middle Eastern and European groups, with group-specific principal components and Firth fallback |
| `05_meta_analysis/` | Fixed-effect meta-analysis of the Central Asian and Middle Eastern groups (METAL) and fixed-effect and random-effects meta-analysis of all three groups (GWAMA) |
| `06_local_ancestry_tractormix/` | Local-ancestry-aware association testing with TRACTOR-Mix (conditional on local-ancestry haplotype counts; dense genetic relationship matrix), quality checks, and local-ancestry sensitivity analyses |
| `07_summary_statistics/` | Export of all genome-wide summary statistics to GWAS Catalog format, with the alternate allele as the effect allele |
| `08_ld_reference_panel/` | Construction of the linkage-disequilibrium reference panels from whole-genome sequencing data (GP2 release 12) |
| `09_conditional_analyses/` | GCTA-COJO stepwise selection and conditional analysis on the SAIGE summary statistics with the whole-genome sequencing LD reference panel, and individual-level reciprocal conditional logistic regression (PLINK 2) |
| `10_finemapping/` | SuSiE-RSS fine-mapping (susieR) |
| `11_cross_method_comparison/` | Comparison of risk-allele odds ratios at the chromosome 12 and SNCA lead variants across the CAT-PD analyses and European data, and the corresponding chromosome 12 forest plot |
| `12_concordance_published_loci/` | Effect-direction concordance of CAT-PD estimates with published index variants from five PD GWAS, with allele harmonisation, exclusion of strand-ambiguous variants, one-sided binomial tests and Pearson correlation |
| `13_polygenic_risk_scores/` | Polygenic risk scores from the Leonard et al. (primary) and Nalls et al. index variants, computed in PLINK 2 from imputed dosages, with association, discrimination (AUC, DeLong's test) and explained variation (Nagelkerke R²) |
| `14_chr12_locus/` | Chromosome 12 locus: technical validation with whole-genome sequencing, search for tagged rarer variants, European look-up, and functional annotation, QTL look-up and colocalisation |
| `15_suggestive_signals/` | Follow-up of the suggestive signals on chromosomes 1q32 and 21 across analyses, with heterogeneity, European look-ups and regional plots |
| `16_sensitivity_analyses/` | Sensitivity analyses of the lead associations |
| `17_figures/` | Plotting scripts for cohort, ancestry and summary figures |

## Software
| **Software** | **Version(s)** | **Resource URL** | **RRID** | **Notes** |
|--------------|----------------|------------------|----------|-----------|
| PLINK | 1.9, 2.0 (v2.00a6) | https://www.cog-genomics.org/plink/1.9/, https://www.cog-genomics.org/plink/2.0/ | SCR_001757 | |
| SAIGE | 1.5.0.2 | https://github.com/saigegit/SAIGE | NA | |
| admix-kit | 0.1.1 | https://github.com/KangchengHou/admix-kit | NA | |
| TRACTOR-Mix | GitHub version obtained March 2026 (no release number) | https://github.com/Atkinson-Lab/Tractor-Mix | SCR_024731 | MIT License; includes `extract_tracts.py` v1.2.0 (original code by Elizabeth G. Atkinson), used for tract extraction |
| METAL | 2011-03-25 | https://csg.sph.umich.edu/abecasis/Metal/ | SCR_002013 | |
| GWAMA | 2.2.2 | https://genomics.ut.ee/en/tools | NA | |
| GCTA | 1.93.2beta | https://yanglab.westlake.edu.cn/software/gcta/ | NA | |
| GMMAT | 1.5.0 | https://github.com/hanchenphd/GMMAT | NA | used for the TRACTOR-Mix null model |
| bcftools | 1.19 | https://samtools.github.io/bcftools/ | SCR_005227 | |
| BEDtools | 2.31.1 | https://bedtools.readthedocs.io/ | SCR_006646 | |
| Ensembl Variant Effect Predictor (VEP) | 115 | https://www.ensembl.org/info/docs/tools/vep/index.html | SCR_007931 | |
| R | 4.3.1 (polygenic risk scores); 4.4.3 (Tractor-Mix); 4.5.2 (all other analyses) | https://www.r-project.org/ | SCR_001905 | Packages: data.table, ggplot2, susieR 0.14.2, coloc 5.2.3, pROC, fmsb |
| Python | 3.9.18 (tract extraction) and 3.12.9 (other analyses) | https://www.python.org/ | SCR_008394 | Packages listed in `requirements.txt` |


## Usage

Each folder's README describes its inputs and steps. Replace the `/path/to/...` placeholders (or copy `config.example.*` files) before running. Later analyses use the summary statistics produced by earlier ones.
