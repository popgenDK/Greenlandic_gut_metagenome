#!/usr/bin/env bash
set -euo pipefail

bfile=plink_file_LCT_flipped # The similar input as the population metagenome GWAS analysis, while the LCT genotypes were flipped, so that we can perform dominant model using GEMMA_REC

out=association_output_for_circular_tree
markers=snp.list # good-quality and valid SNP for GRM construction

[[ -s "$out/jobs.tsv" && -s "$markers" ]]

while IFS=$'\t' read -r job variant; do
    dir=$out/$job
    prefix=$dir/$job
    printf '%s\n' "$variant" > "$prefix.snp"
    plink --bfile "$bfile" --keep-allele-order --keep "$prefix.indvs" \
        --make-bed --maf 0.01 --threads 6 --out "$prefix"
    awk 'NR==FNR {keep[NR]=$1 FS $2; next} $1 FS $2 != keep[FNR] {exit 1}
         END {if (FNR != length(keep)) exit 1}' "$prefix.indvs" "$prefix.fam"

    # GEMMA_REC is a modified version of GEMMA, source code: https://github.com/popgenDK/GEMMAREC/tree/main
    GEMMAREC -bfile "$prefix" -gk 2 -snps "$markers" -maf 0.05 -miss 1 -r2 1 \
        -p "$prefix.pheno" -c "$prefix.covar" -outdir "$dir" -o "$job.gemma.rec"
    GEMMAREC -bfile "$prefix" -model rec -minor -p "$prefix.pheno" -c "$prefix.covar" \
        -lmm 3 -maf 0 -miss 1 -r2 1 -outdir "$dir" -o "$job.gemma.rec.scan" \
        -snps "$prefix.snp" -k "$prefix.gemma.rec.sXX.txt"
    mv "$prefix.gemma.rec.scan.assoc.txt" "$prefix.gemma.rec.assoc.txt"
done < "$out/jobs.tsv"
