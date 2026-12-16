# Expected aggregate results

Small floating-point differences across software or BLAS implementations are
acceptable.

## Reported analysis (SAIGE statistics)

### Inputs
- GWAS sample size: 6259
- Regional variants (chr4:89,200,000-90,200,000; GRCh38): 5123, each matched to
  exactly one imputed dosage record (45 additional records at overlapping
  positions excluded)
- Lead variant: rs356182 (p = 1.37 x 10^-9)
- Beta allele column: `effect_allele`

### Consistency diagnostics
| LD source | estimate_s_rss | lead abs. kriging z diff | flagged variants |
|---|---:|---:|---:|
| Exact-sample raw | 0.0013 | 0.26 | 0 |
| Exact-sample covariate-residualised | 0.00089 | 0.42 | 0 |

Decision: numerical thresholds passed (estimate_s_rss <= 0.05; kriging
difference at the lead <= 4); no variant flagged in either LD matrix.

### SuSiE-RSS (L = 10, coverage 0.95, min_abs_corr 0.5)
| Model | Credible sets | Top variant (PIP) | rs356182 PIP |
|---|---:|---|---:|
| Primary: residualised in-sample LD, L = 10 | 0 (none met the purity threshold) | rs28412513 (0.058) | 0.032 |
| Sensitivity: residualised LD, L = 1 | 0 | rs356182 (0.068) | 0.068 |
| Sensitivity: raw in-sample LD, L = 10 | 1 (48 variants; coverage 0.951; min abs r 0.863) | rs28412513 (0.072) | 0.0007 |

Primary model: 25 variants with PIP > 0.01. The credible set in the raw-LD
model contains only variants of the rs28412513 haplotype (r^2 0.22-0.26 with
rs356182). The signal cannot be resolved between rs356182 and the rs28412513
haplotype.
