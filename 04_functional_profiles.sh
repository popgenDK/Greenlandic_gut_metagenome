#!/usr/bin/env bash
set -euo pipefail

# ====================================
# ===== Step: Inputs and settings
# ====================================
SAMPLE=${1:?supply the method 01 sample name}
CLEAN="qc/$SAMPLE"
PROFILE="taxonomy/$SAMPLE/metaphlan.tsv"
DB=/path/to/biobakery/humann_db.202410
# DB version: Chocophlan: v201901_v31;  Protein: uniref90_201901b_full.dmnd
OUT="humann/$SAMPLE"
mkdir -p "$OUT"

# ====================================
# ===== Step: Estimate gene families and MetaCyc pathways with HUMAnN 3.9
# ====================================

cat "$CLEAN/${SAMPLE}_"{1,2}.trim.nh.fq.gz > "$OUT/paired.fq.gz"
humann -i "$OUT/paired.fq.gz" -o "$OUT" --input-format fastq.gz --output-basename "$SAMPLE" \
  --taxonomic-profile "$PROFILE" --nucleotide-database "$DB/chocophlan" \
  --protein-database "$DB/uniref" --threads 16

# ====================================
# ===== Step: Normalize pathway abundance
# ====================================
for unit in cpm relab; do
  humann_renorm_table -i "$OUT/${SAMPLE}_pathabundance.tsv" -u "$unit" -m community -o "$OUT/pathways.$unit.tsv"
done

# ====================================
# ===== Step: Separate total abundance and organism contributions
# ====================================
awk 'NR==1 || index($1,"|")==0' "$OUT/pathways.relab.tsv" > "$OUT/pathways.total.tsv"
awk 'NR==1 || index($1,"|")>0' "$OUT/pathways.relab.tsv" > "$OUT/pathways.stratified.tsv"
# Join total columns by pathway across samples for method 11.
