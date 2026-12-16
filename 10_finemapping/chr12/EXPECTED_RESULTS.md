# Expected aggregate results

Small floating-point differences across software or BLAS implementations are
acceptable.

## Reported analysis (SAIGE statistics)

### Inputs
- GWAS sample size: 6259
- Regional variants (chr12:22,950,000-23,050,000): 451
- Lead variant: rs10743448 (z = -5.95, p = 2.71 x 10^-9)
- Beta allele column: `effect_allele`

### Consistency diagnostics
| LD source | estimate_s_rss | lead abs. kriging z diff | flagged variants |
|---|---:|---:|---:|
| Exact-sample raw | 0.000197 | 1.215 | 0 |
| Exact-sample covariate-residualised | 0.000112 | 1.439 | 0 |

Decision: REVIEW (numerical thresholds passed). Kriging diagnostic plots were
reviewed: observed and expected z-scores lay along the identity line, the
signal variants at both extremes lay on the line, and no outliers were present.

### SuSiE-RSS (L = 10, coverage 0.95, min_abs_corr 0.5)
| Model | Credible sets | CS1 variants | CS1 coverage | purity (min abs r) |
|---|---:|---|---:|---:|
| Primary: residualised in-sample LD, L = 10 | 1 | rs10743448; rs78334131 | 0.999 | 0.917 |
| Sensitivity: residualised LD, L = 1 | 1 | rs10743448; rs78334131 | 0.999 | 0.917 |
| Sensitivity: raw in-sample LD, L = 10 | 1 | rs10743448; rs78334131 | 0.999 | 0.917 |

PIPs (primary): rs10743448 0.889; rs78334131 0.110 (r^2 = 0.84); rs80184703,
rs7316156, rs75354144 and rs10842093 each <= 0.0003 (r^2 with lead 0.72-0.74).

