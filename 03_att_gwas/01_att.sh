#!/usr/bin/env bash
# ATT: admix-kit association test, without quantile normalisation (--quantile-normalize False)


# ---- Environment setup: use the admix-kit conda env without activating it ----
ENV=/path/to/cohort_data/miniconda3/envs/admixkit_386
export PATH=$ENV/bin:$PATH; unset _CONDA_PYTHON_SYSCONFIGDATA_NAME
SC=$(ls $ENV/lib/python3.8/_sysconfigdata*.py 2>/dev/null | head -1 | xargs -r basename | sed 's/\.py$//')
[ -n "$SC" ] && export _PYTHON_SYSCONFIGDATA_NAME=$SC
export ADMIX=$ENV/bin/admix
export A=/path/to/cohort_data/CATPD_GWAS/DATA/ANALYSIS/ATT_GWAS
export M=/path/to/cohort_data/CATPD_GWAS/DATA/META
export W=/path/to/project/Post_GWAS/GWAS_analysis/12_att

# ---- Run the ATT test for one chromosome (chromosome number passed as $1) ----
run () { c=$1; [ -f $W/chr$c.done ] && return 0
  $ADMIX assoc --pfile $A/chr$c.unrelated --pheno $M/CATPD_unrel.cov --family binary --method ATT \
    --quantile-normalize False --out $W/chrom${c}_ATT > $W/chr$c.log 2>&1 \
    && touch $W/chr$c.done && echo "[$(date '+%F %T')] chr$c done" || echo "[$(date '+%F %T')] chr$c FAILED"; }
export -f run

# ---- Launch all 22 chromosomes at once (-P 22 = 22 parallel jobs) ----
echo "[$(date '+%F %T')] starting 22 chromosomes"
seq 1 22 | xargs -P 22 -I{} bash -c 'run {}'

# ---- Combine and QC the results in R ----
/usr/bin/Rscript -e '
library(data.table); W <- Sys.getenv("W")
d <- rbindlist(lapply(1:22, function(c) fread(file.path(W, sprintf("chrom%d_ATT.ATT.assoc", c)))[, CHR := c]))
lam <- function(p) round(median(qchisq(p[is.finite(p)],1,lower.tail=FALSE))/qchisq(.5,1),3)
cat("all variants:", nrow(d), "| lambda", lam(d$P), "\n")
d <- d[N >= 0.95*5998]
cat("after call-rate filter (N >= 95%):", nrow(d), "| lambda", lam(d$P), "\n")
fwrite(d, file.path(W, "ATT_allchr_callrate95.tsv.gz"), sep="\t")
cat("genome-wide significant:\n"); print(d[P < 5e-8][order(P)])'
echo "[$(date '+%F %T')] ALL DONE"
