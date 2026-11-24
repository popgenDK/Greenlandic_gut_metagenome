#!/usr/bin/env bash
set -euo pipefail

# ====================================
# ===== Step: Inputs and settings
# ====================================
SAMPLE=${1:?supply the method 01 sample name}
R1="qc/$SAMPLE/${SAMPLE}_1.trim.nh.fq.gz"
R2="qc/$SAMPLE/${SAMPLE}_2.trim.nh.fq.gz"
DB=/path/to/Kraken2/20240831/bacteria
MPA_DB=/path/to/biobakery/metaphlan_db.202403
MPA_INDEX=mpa_vJun23_CHOCOPhlAnSGB_202403
OUT="taxonomy/$SAMPLE"

BUILD_DB=${BUILD_DB:-0}
FASTA_DIR=${FASTA_DIR:-.} # folder contains bacteria genome assemblies from NCBI
DB=${KRAKEN_DB:-$DB} #Kraken database folder
mkdir -p "$OUT"

# ====================================
# ===== Step: Prepare the dated bacterial reference once
# ====================================
if [[ "$BUILD_DB" == 1 ]]; then
  : "${KRAKEN_DB:?set KRAKEN_DB to a fresh working copy of the dated database}"
  assemblies=(GCF_000154465.1 GCF_025992865.1 GCF_001405615.1)
  # The three genomes were top-10 abundant species identified by MetaPhlAn4 but missing in Kraken2 in our prelimilary analysis
  taxids=(445970 40518 301302)
  for i in "${!assemblies[@]}"; do
    files=("$FASTA_DIR/${assemblies[i]}"*_genomic.fna.gz)
    [[ ${#files[@]} == 1 && -f "${files[0]}" ]]
    tagged="$OUT/${assemblies[i]}.fna"
    gzip -dc "${files[0]}" | sed "s/^>/>kraken:taxid|${taxids[i]}|/" > "$tagged"
    kraken2-build --add-to-library "$tagged" --db "$DB"
  done
  kraken2-build --build --db "$DB" --kmer-len 35
  bracken-build -d "$DB" -k 35 -l 150
fi

# ====================================
# ===== Step: Classify paired reads with Kraken2 2.1.2
# ====================================
kraken2 --paired --gzip-compressed --use-names --db "$DB" --threads 8 \
  --report "$OUT/kraken.report" "$R1" "$R2" > /dev/null

# ====================================
# ===== Step: Estimate relative abundance at four ranks with Bracken 2.9
# ====================================
# The archived database sometimes emitted missing/nonstandard ranks for the
# root, cellular organisms and domains. Keep the usual six-column report.
awk -F '\t' 'BEGIN {OFS=FS; rank[1]="R"; rank[131567]="R1";
                       rank[2]="D"; rank[2157]="D"; rank[2759]="D"}
  {id=$(NF-1); if (id in rank) print $1,$2,$3,rank[id],id,$NF; else print $0}' \
  "$OUT/kraken.report" > "$OUT/bracken_input.report"
for rank in S G F P; do
  bracken -d "$DB" -i "$OUT/bracken_input.report" -o "$OUT/$rank.bracken" -r 150 -l "$rank"
done
# Assemble fraction_total_reads from each sample into a matrix for each rank.

# ====================================
# ===== Step: Generate the supporting MetaPhlAn 4.1.1 profile
# ====================================
metaphlan "$R1,$R2" --input_type fastq --bowtie2db "$MPA_DB" --index "$MPA_INDEX" \
  --min_alignment_len 75 --nproc 8 -o "$OUT/metaphlan.tsv"
