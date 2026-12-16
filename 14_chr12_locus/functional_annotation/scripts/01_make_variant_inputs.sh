#!/usr/bin/env bash
# Step 'variant-inputs': writes the fixed inputs used by the later steps: the six chromosome 12
# variants in the high-LD interval with rs10743448 (GRCh38 TSV and BED; independently checked hg19
# BED) and the high-LD interval itself in hg19 and GRCh38.
set -euo pipefail
source "$(cd "$(dirname "$0")/.." && pwd)/config/project.env"

mkdir -p "$FUNC_DIR" "$CHROM_DIR/inputs"

cat > "$FUNC_DIR/chr12_six_variants_GRCh38.tsv" <<'EOF'
chrom	pos	ref	alt	rsid
chr12	23009356	A	C	rs7316156
chr12	23011838	C	A	rs80184703
chr12	23013449	C	A	rs75354144
chr12	23015217	G	C	rs10842093
chr12	23030103	T	C	rs78334131
chr12	23030918	C	G	rs10743448
EOF

awk 'BEGIN{OFS="\t"} NR>1 {print $1,$2-1,$2,$5}' \
  "$FUNC_DIR/chr12_six_variants_GRCh38.tsv" \
  > "$FUNC_DIR/chr12_six_variants_GRCh38.bed"

# These hg19 coordinates were independently checked for the six variants.
# Script 05 compares them with a fresh UCSC liftOver result before annotation.
cat > "$FUNC_DIR/chr12_six_variants_hg19_verified.bed" <<'EOF'
chr12	23162289	23162290	rs7316156
chr12	23164771	23164772	rs80184703
chr12	23166382	23166383	rs75354144
chr12	23168150	23168151	rs10842093
chr12	23183036	23183037	rs78334131
chr12	23183851	23183852	rs10743448
EOF

cat > "$CHROM_DIR/inputs/chr12_highLD_interval_hg19.bed" <<'EOF'
chr12	23157289	23188852	chr12_PD_highLD_interval
EOF

cat > "$CHROM_DIR/inputs/chr12_highLD_interval_GRCh38.bed" <<'EOF'
chr12	23004355	23035918	chr12_PD_highLD_interval
EOF

printf 'Variant inputs written under %s\n' "$FUNC_DIR"
