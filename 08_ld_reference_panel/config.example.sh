#!/usr/bin/env bash
# =============================================================================
# CAT-PD LD reference panel — configuration
#
# Edit ONLY this file to run on a different system. All other scripts source it.
# =============================================================================

# --- Software -----------------------------------------------------------------
# PLINK 2.00a6 AVX2 (23 Nov 2023) was used for the published panels.
# Later 2.00a builds are expected to reproduce identical output, but the
# variant counts in README.md were generated with a6.
PLINK2=plink2

# --- Input: GP2 release 12 (GRCh38) -------------------------------------------
# Chromosome-level PLINK 2 binary filesets, one per chromosome:
#   ${GP2R12_PFILE}/chr4.{pgen,pvar,psam}
GP2R12_PFILE=/path/to/GP2_release12/plink_pfiles

# Per-chromosome VCFs from the same release (used for the KCNH1 locus only):
#   ${GP2R12_VCF}/chr1.vcf.gz
GP2R12_VCF=/path/to/GP2_release12/vcf

# --- Output -------------------------------------------------------------------
OUTDIR=/path/to/output/LD_panel
RELDIR=${OUTDIR}/relatedness_check

# --- Sample exclusion list ----------------------------------------------------
# Tab-delimited, header "#FID<TAB>IID". Not distributed (participant identifiers); see README.
# See README.md "Sample exclusion".
EXCLUDE=${OUTDIR}/exclude_samples.txt

# --- Loci (GRCh38) ------------------------------------------------------------
# Windows are those used in the published analysis. SNCA and chr12 are 1 Mb;
# KCNH1 is 2 Mb.
declare -A LOCI=(
  [SNCA]="4:89200000-90200000"
  [chr12_novel]="12:22530000-23530000"
  [KCNH1_chr1]="1:209708067-211708067"
)

# Which loci are built from pfiles vs VCF (see README.md "Two extraction routes")
PFILE_LOCI=(SNCA chr12_novel)
VCF_LOCI=(KCNH1_chr1)

# --- Relatedness --------------------------------------------------------------
KING_CUTOFF=0.0884          # excludes 2nd-degree relatives and closer
PRUNE_CHRS=(1 2 3)          # chromosomes used for genome-wide relatedness
PRUNE_MAF=0.05
PRUNE_PARAMS="200 50 0.2"   # --indep-pairwise window, step, r2
THREADS=16
