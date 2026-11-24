#!/usr/bin/env bash
set -euo pipefail

bfile=plink_file # The plink file from Frederik Filip Stæger (2025)
out=/path/to/output
grm_markers=snp.list # good-quality and valid SNP for GRM construction

# GEMMA tool https://github.com/popgenDK/GEMMAREC/tree/main/gemmaPopgen
add=${GEMMA_ADD:-gemmaADD}
rec=${GEMMA_REC:-gemmaPopgen}
dom=${GEMMA_DOM:-gemmaPopgen}
threads=6
[[ -s "$grm_markers" && -s "$out/jobs.txt" ]]

while IFS= read -r job; do
    dir=$out/$job
    prep=$dir/$job
    for model in add rec dom; do
        model_job=${job}_$(printf "%s" "$model" | tr "[:lower:]" "[:upper:]")
        model_dir=$dir/$model_job
        prefix=$model_dir/$model_job
        result=$model_job.gemma.$model
        mkdir -p "$model_dir/variant_chunks"
        case "$model" in
            add) flags=() ;;
            rec) flags=(-model rec -minor) ;;
            dom) flags=(-model dom -minor) ;;
        esac

        plink --bfile "$bfile" --keep-allele-order --keep "$prep.indvs" \
            --make-bed --maf 0.01 --threads "$threads" --out "$prefix"
        awk 'NR==FNR {keep[NR]=$1 FS $2; next} $1 FS $2 != keep[FNR] {exit 1}
             END {if (FNR != length(keep)) exit 1}' "$prep.indvs" "$prefix.fam"

        gemmaPopgen -bfile "$prefix" -gk 2 -snps "$grm_markers" -maf 0.05 -miss 1 -r2 1 \
            -p "$prep.pheno" -c "$prep.covar" -outdir "$model_dir" -o "$result"

        cut -f 2 "$prefix.bim" > "$prefix.vars"
        split -n "l/36" -d --additional-suffix=.txt "$prefix.vars" "$model_dir/variant_chunks/"
        parallel --quote --halt soon,fail=1 --jobs "$threads" \
            gemmaPopgen -bfile "$prefix" ${flags[@]+"${flags[@]}"} -p "$prep.pheno" -c "$prep.covar" \
            -lmm 3 -maf 0 -miss 1 -r2 1 -outdir "$model_dir" -o "$result.{/.}" -snps '{}' \
            -k "$prefix.gemma.$model.sXX.txt" ::: "$model_dir"/variant_chunks/*.txt > "$prefix.gemma.$model.log.txt"

        {
            head -n 1 "$prefix.gemma.$model.00.assoc.txt"
            for file in "$prefix.gemma.$model".??.assoc.txt; do tail -n +2 "$file"; done
        } | gzip > "$prefix.gemma.$model.assoc.txt.gz.tmp"
        mv "$prefix.gemma.$model.assoc.txt.gz.tmp" "$prefix.gemma.$model.assoc.txt.gz"
        cat "$prefix.gemma.$model".??.log.txt > "$prefix.gemma.$model.chunklogs.txt"
    done
done < "$out/jobs.txt"
