#!/usr/bin/env bash
# Does rs10743448 tag a rarer (population-specific) variant? WGS-based search in CAT-PD, compared with 1000 Genomes.
#  1 regional association scan (+/-500 kb) with WGS genotypes, all variants with minor allele count >= 3
#  2 LD (r2, D') of every variant with the lead in CAT-PD WGS
#  3 conditional analyses: all variants | lead, and lead | each top candidate
#  4 LD and frequencies of the same variants in 1000 Genomes super-populations (phased high-coverage data)
# Writes summary tables only.  Usage: bash chr12_haplotype_search.sh
set -euo pipefail
OUT=/path/to/project/analysis/chr12_haplotype_search; mkdir -p $OUT; cd $OUT
W=/path/to/cohort_data/CAT-PD/DATA/WGS/GP2R12/plink_pfiles/chr12
M=/path/to/cohort_data/GWAS_FILES/apr5/input/meta/WGS_CATPD_covariate_for_plink.cov
K=/path/to/cohort_data/GWAS_FILES/reference/OneThousand/CCDG_14151_B01_GRM_WGS_2020-08-05_chr12.filtered.shapeit2-duohmm-phased.vcf.gz
RS=/path/to/cohort_data/miniconda3/envs/tractormix/bin/Rscript
LEAD=12:23030918:C:G; SECOND=12:23030103:T:C; FROM=22530918; TO=23530918
IDS="--set-all-var-ids @:#:\$r:\$a --new-id-max-allele-len 100 missing --output-chr 26"
awk 'BEGIN{OFS="\t"} NR==1{$1="IID"; print "#FID", $0; next} {print $1, $0}' $M > cov.txt
awk 'NR>1{print $1, $1}' $M > keep.txt
COV="--pheno cov.txt --pheno-name DISEASE --covar cov.txt --covar-name SEX,AGE,PC1-PC10 --covar-variance-standardize"
echo "== 1. WGS region +/-500 kb (MAC >= 3)"
plink2 --pfile $W --chr 12 --from-bp $FROM --to-bp $TO --keep keep.txt --mac 3 $IDS --make-pgen --out tmp_region > /dev/null
awk '!/^#/ && $3!="."{print $3}' tmp_region.pvar | sort | uniq -u > ok_ids.txt          # drop erased and duplicated IDs
plink2 --pfile tmp_region --extract ok_ids.txt --make-pgen --out region > /dev/null; rm -f tmp_region.*
echo "   variants: $(grep -vc '^#' region.pvar) | samples: $(grep -vc '^#' region.psam)"
plink2 --pfile region $COV --glm hide-covar firth-fallback cols=+a1freqcc,+a1countcc --out assoc > /dev/null
echo "== 2. LD with the lead (CAT-PD WGS)"
plink2 --pfile region --r2-unphased --ld-snp $LEAD --ld-window-kb 600 --ld-window 1000000 --ld-window-r2 0 --out ld_lead > /dev/null
echo "== 3. conditional analyses"
plink2 --pfile region $COV --condition $LEAD --glm hide-covar firth-fallback --out cond_on_lead > /dev/null
$RS -e 'suppressPackageStartupMessages(library(data.table)); a <- fread(list.files(".", "^assoc[.].*glm")[1]); a <- a[TEST == "ADD" & is.finite(P)][order(P)]
        writeLines(head(setdiff(a$ID, "'$LEAD'"), 25), "top_candidates.txt"); writeLines(unique(c("'$LEAD'", a[P < 0.05]$ID)), "dprime_ids.txt")'
plink2 --pfile region --extract dprime_ids.txt --export A --out cand > /dev/null      # genotypes for D' (EM) of nominally associated variants
: > lead_given_candidate.tsv
while read v; do
  plink2 --pfile region --extract <(printf "%s\n%s\n" $LEAD $v) $COV --condition $v --glm hide-covar firth-fallback --out lc > /dev/null 2>&1 || continue
  f=$(ls lc.*glm.* | head -1); awk -v c=$v -v L=$LEAD 'NR==1{for(i=1;i<=NF;i++) if($i=="P") p=i; next} $3==L{print c"\t"$p}' $f >> lead_given_candidate.tsv; rm -f lc.*
done < top_candidates.txt
echo "== 4. 1000 Genomes (high-coverage, phased)"
P=$(ls $(dirname $K)/*ped*population* $(dirname $K)/*panel* $(dirname $K)/*sample*info* 2>/dev/null | head -1 || true)
plink2 --vcf $K --chr 12 --from-bp $FROM --to-bp $TO $IDS --extract ok_ids.txt --force-intersect --make-pgen --out kg > /dev/null
if [ -n "$P" ]; then
  echo "   population file: $P"
  for sp in EUR SAS EAS AFR AMR; do
    awk -v s=$sp 'NR==1{for(i=1;i<=NF;i++) if($i=="SampleID"||$i=="sample"||$i=="Sample"||$i=="sample_id") c=i; if(!c) c=1; next} {for(i=1;i<=NF;i++) if($i==s){print $c; break}}' $P > kg_$sp.ids
    [ -s kg_$sp.ids ] || continue
    plink2 --pfile kg --keep kg_$sp.ids --r2-phased cols=+dprimeabs --ld-snp $LEAD --ld-window-kb 600 --ld-window 1000000 --ld-window-r2 0 --out kg_ld_$sp > /dev/null 2>&1 || true
    plink2 --pfile kg --keep kg_$sp.ids --freq --out kg_freq_$sp > /dev/null
  done
else
  echo "   no population file found: 1000 Genomes LD computed across all samples"
  plink2 --pfile kg --r2-phased cols=+dprimeabs --ld-snp $LEAD --ld-window-kb 600 --ld-window 1000000 --ld-window-r2 0 --out kg_ld_ALL > /dev/null 2>&1 || true
  plink2 --pfile kg --freq --out kg_freq_ALL > /dev/null
fi
echo "== 5. summary"
$RS - <<'RCODE'
suppressPackageStartupMessages(library(data.table)); options(width = 250)
a <- fread(list.files(".", "^assoc[.].*glm")[1])[TEST == "ADD"]
a <- a[, .(ID, POS, REF, ALT, A1, A1_CASE_FREQ, A1_CTRL_FREQ, A1_CASE_CT, A1_CTRL_CT, OR, P)]
rdl <- function(f) { if (!file.exists(f)) return(NULL); x <- fread(f); r <- grep("R2", names(x), value = TRUE)[1]; d <- grep("PRIME|D'", names(x), value = TRUE)[1]
  x[, .(ID = ID_B, r2 = get(r), Dprime = if (!is.na(d)) get(d) else NA_real_)] }
l <- rdl("ld_lead.vcor"); if (!is.null(l)) a <- merge(a, l[, .(ID, r2)], by = "ID", all.x = TRUE)
dprime_em <- function(x, y) {             # two-locus haplotype frequencies by EM from unphased genotypes (0/1/2 copies)
  ok <- is.finite(x) & is.finite(y); n <- table(factor(round(x[ok]), 0:2), factor(round(y[ok]), 0:2)); pA <- mean(x[ok]) / 2; pB <- mean(y[ok]) / 2
  h <- c(AB = pA * pB, Ab = pA * (1 - pB), aB = (1 - pA) * pB, ab = (1 - pA) * (1 - pB))
  for (it in 1:500) { w <- unname(h["AB"] * h["ab"] / (h["AB"] * h["ab"] + h["Ab"] * h["aB"])); if (!is.finite(w)) w <- 0.5
    c4 <- c(AB = 2*n[3,3] + n[3,2] + n[2,3] + w*n[2,2], Ab = 2*n[3,1] + n[3,2] + n[2,1] + (1-w)*n[2,2],
            aB = 2*n[1,3] + n[1,2] + n[2,3] + (1-w)*n[2,2], ab = 2*n[1,1] + n[1,2] + n[2,1] + w*n[2,2])
    hn <- c4 / sum(c4); if (max(abs(hn - h)) < 1e-10) { h <- hn; break }; h <- hn }
  D <- h["AB"] - pA * pB; Dmax <- if (D >= 0) min(pA * (1 - pB), (1 - pA) * pB) else min(pA * pB, (1 - pA) * (1 - pB))
  unname(if (Dmax > 0) abs(D) / Dmax else NA_real_) }
if (file.exists("cand.raw")) { g <- fread("cand.raw"); gc <- names(g)[-(1:6)]; lc <- grep("^12:23030918:C:G_", gc, value = TRUE)
  if (length(lc)) { dp <- data.table(ID = sub("_[^_]+$", "", gc), Dprime = sapply(gc, function(v) dprime_em(g[[lc]], g[[v]])))
    a <- merge(a, dp, by = "ID", all.x = TRUE) } }
if (!"Dprime" %in% names(a)) a[, Dprime := NA_real_]
cl <- fread(list.files(".", "^cond_on_lead[.].*glm")[1])[TEST == "ADD", .(ID, OR_cond_lead = OR, P_cond_lead = P)]
a <- merge(a, cl, by = "ID", all.x = TRUE)
if (file.size("lead_given_candidate.tsv") > 0) { lg <- fread("lead_given_candidate.tsv", header = FALSE, col.names = c("ID", "P_lead_given_this"))
  a <- merge(a, lg, by = "ID", all.x = TRUE) }
for (f in list.files(".", "^kg_ld_.*vcor$")) { sp <- sub("kg_ld_(.*)[.]vcor", "\\1", f); x <- rdl(f); setnames(x, c("ID", paste0("r2_1KG_", sp), paste0("Dp_1KG_", sp))); a <- merge(a, x, by = "ID", all.x = TRUE) }
for (f in list.files(".", "^kg_freq_.*afreq$")) { sp <- sub("kg_freq_(.*)[.]afreq", "\\1", f); x <- fread(f)[, .(ID, ALT_FREQ_1KG = ALT_FREQS)]; setnames(x, 2, paste0("ALTfreq_1KG_", sp)); a <- merge(a, x, by = "ID", all.x = TRUE) }
fwrite(a[order(P)], "chr12_region_scan_full.tsv", sep = "\t")
lead <- a[ID == "12:23030918:C:G"]; cat("\nLead in WGS: "); print(lead[, .(ID, A1, A1_CASE_FREQ, A1_CTRL_FREQ, OR, P)])
cat("\n=== A. top 20 variants by WGS association P ===\n")
print(a[order(P)][1:20, .SD, .SDcols = intersect(c("ID", "A1", "A1_CASE_FREQ", "A1_CTRL_FREQ", "OR", "P", "r2", "Dprime", "P_cond_lead", "P_lead_given_this"), names(a))], digits = 3)
cat("\n=== B. rarer variants on the risk haplotype: |D'| >= 0.8 with the lead, MAF < lead MAF, P < 0.05 ===\n")
lmaf <- min(lead$A1_CTRL_FREQ, 1 - lead$A1_CTRL_FREQ)
b <- a[abs(Dprime) >= 0.8 & pmin(A1_CTRL_FREQ, 1 - A1_CTRL_FREQ) < lmaf & P < 0.05][order(P)]
cols <- intersect(c("ID", "A1", "A1_CASE_CT", "A1_CTRL_CT", "A1_CASE_FREQ", "A1_CTRL_FREQ", "OR", "P", "r2", "Dprime", "P_cond_lead", "P_lead_given_this", grep("1KG", names(a), value = TRUE)), names(a))
if (nrow(b)) print(b[, ..cols], digits = 3) else cat("none\n")
cat("\n=== C. variants that explain the lead (lead P > 0.05 when conditioning on them) ===\n")
if ("P_lead_given_this" %in% names(a)) { cc <- a[P_lead_given_this > 0.05][order(P)]; if (nrow(cc)) print(cc[, ..cols], digits = 3) else cat("none among the top 25\n") }
cat("\n=== D. LD of the lead's best proxies, CAT-PD vs 1000 Genomes ===\n")
print(a[r2 >= 0.5][order(-r2)][1:min(.N, 15), .SD, .SDcols = intersect(c("ID", "A1_CTRL_FREQ", "r2", "Dprime", grep("1KG", names(a), value = TRUE)), names(a))], digits = 3)
cat("\nfull table: chr12_region_scan_full.tsv\n")
RCODE
