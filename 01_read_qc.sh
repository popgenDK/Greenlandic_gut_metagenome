#!/usr/bin/env bash
set -euo pipefail

# ====================================
# ===== Step: Inputs and settings
# ====================================
# Repeat for each entry in the 704 + 34 library manifests.
R1=SAMPLE_READS_1.fq.gz
R2=SAMPLE_READS_2.fq.gz
SAMPLE=$(basename "$R1" _1.fq.gz)
OUT="qc/$SAMPLE"
BWA=bwa # bwa-0.7.18
REF=T2T_CHM13v2/T2T_CHM13v2plusY # bwa index prefix
mkdir -p "$OUT"

# ====================================
# ===== Step: Trim paired reads with fastp 0.23.4
# ====================================
ADAPTER_FWD=AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA
ADAPTER_RVS=AAGTCGGATCGTAGCCATGTCGTTCTGTGAGCCAAGGAGTTG
fastp -i ${R1} -I ${R2} -o "$OUT/1.trim.fq.gz" -O "$OUT/2.trim.fq.gz"  -l 50 -q 20 -w 8 -j "$OUT/fastp.json" -h "$OUT/fastp.html" --adapter_sequence ${ADAPTER_FWD} --adapter_sequence_r2 ${ADAPTER_RVS} --trim_poly_x --poly_x_min_len 10

# ====================================
# ===== Step: Map to T2T-CHM13v2 plus Y with BWA-MEM
# ====================================
"$BWA" mem "$REF" "$OUT/1.trim.fq.gz" "$OUT/2.trim.fq.gz" | samtools view -bS -o "$OUT/all.bam" -

# ====================================
# ===== Step: Collect names with at least 100 non-softclipped bases
# ====================================
# how we define the mapped reads: the read should have mapped flag (unmapped reads have qlen==0), and soft clip should not be longer than 50 (we have 150bp read length) 
samtools view -e 'qlen-sclen>=100' -S -h "$OUT/all.bam" | samtools collate -u -O - | samtools vikew -S | awk '{print $1}' |uniq > "$OUT/host.names"

# ====================================
# ===== Step: Exclude both mates and export non-human reads
# ====================================
samtools view -bS -N "^$OUT/host.names" "$OUT/all.bam" | samtools collate -O - | \
  samtools fastq -1 "$OUT/${SAMPLE}_1.trim.nh.fq.gz" -2 "$OUT/${SAMPLE}_2.trim.nh.fq.gz" -s /dev/null -0 /dev/null -N -c 6 -s /dev/null -0 /dev/null -
