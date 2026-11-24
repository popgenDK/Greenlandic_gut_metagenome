#!/usr/bin/env bash
set -euo pipefail

# ====================================
# ===== Step: Inputs and settings
# ====================================
INDS=inds.list
OUT=output_directory
COHORT=mega-sites-maf0.01_geno0.01_LDpruned_mind0.8 # preprocessed Greeland population genetics data, obtained from Frederik Filip Stæger, etc. Nature (2025)
PCAONE=PCAone # v0.7.2


# ====================================
# ===== Step: Select gut donors and repeat variant QC
# ====================================
awk 'NR==FNR{a[$NF]; next} ($2 in a){print $1, $2}' "$INDS" "${COHORT}.fam" > "${OUT}.keep"

plink2 --bfile "$COHORT" --keep "${OUT}.keep" \
  --geno 0.01 --maf 0.01 \
  --make-bed --out "${OUT}.subset"

# ====================================
# ===== Step: Compute ten host PCs
# ====================================
"$PCAONE" -b "${OUT}.subset" -k 10 -o "${OUT}.subset_k10"

# ====================================
# ===== Step: Restore participant order and report subset size
# ====================================
EIG="${OUT}.subset_k10.eigvecs2"
RES="${OUT}.subset_k10.inds_order.eigvecs2"
HDR=$(awk 'NR==FNR{a[$2]; next} FNR==1{print ($2 in a) ? 0 : 1; exit}' "${OUT}.subset.fam" "$EIG")

{ (( HDR )) && head -1 "$EIG"
  awk -v h="$HDR" 'NR==FNR{if(FNR>h) v[$2]=$0; next}
       NF && $1 !~ /^#/{ if(!($NF in v)){print "missing: " $NF > "/dev/stderr"; next} print v[$NF] }' \
    "$EIG" "$INDS"
} > "$RES"

if diff -q <(awk -v h="$HDR" 'NR>h{print $2}' "$RES") <(awk 'NF && $1 !~ /^#/{print $NF}' "$INDS") > /dev/null; then
  echo "OK: $(( $(wc -l < "$RES") - HDR )) individuals, order identical to INDS"
else
  echo "ERROR: missing individuals or order mismatch"; exit 1
fi
echo "SNPs used: $(wc -l < "${OUT}.subset.bim")"
echo "Result: $RES"
