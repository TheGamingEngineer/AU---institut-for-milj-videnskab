#!/bin/bash

# ================================================
# CONFIGURATION
# ================================================
RAWDATA="../../data_3/akba/pooled_assembly"
OUTPUT="../../data_3/akba/Viral_ID"


MERGED_VIBRANT="$OUTPUT/merged_VIBRANT_viral.tsv"
MERGED_VIBRANT_NON="$OUTPUT/merged_VIBRANT_non_viral.tsv"

echo -e "sample\tscaffold\ttotal_genes\tall_KEGG\tKEGG_vscore\tall_Pfam\tPfam_vscore\tall_VOG\tVOG_vscore\tKEGG_int-rep\tKEGG_zero\tPfam_int-rep\tPfam_zero\tVOG_redoxin\tVOG_rec-tran\tVOG_int\tVOG_RnR\tVOG_DNA\tKEGG_restriction_check\tKEGG_toxin_check\tVOG_special_annotation_check\tp_v_check\tp_k_check\tk_v_check\tk_check\tp_check\tv_check\th_check" > "$MERGED_VIBRANT"

echo -e "sample\tscaffold\ttotal_genes\tall_KEGG\tKEGG_vscore\tall_Pfam\tPfam_vscore\tall_VOG\tVOG_vscore\tKEGG_int-rep\tKEGG_zero\tPfam_int-rep\tPfam_zero\tVOG_redoxin\tVOG_rec-tran\tVOG_int\tVOG_RnR\tVOG_DNA\tKEGG_restriction_check\tKEGG_toxin_check\tVOG_special_annotation_check\tp_v_check\tp_k_check\tk_v_check\tk_check\tp_check\tv_check\th_check" > "$MERGED_VIBRANT_NON"

for d in "$OUTPUT"/*/vibrant_out; do
    [ -d "$d" ] || continue
    sample=$(basename "$(dirname "$d")")
    vibrant_table="$d/VIBRANT_results_${sample}_clean/VIBRANT_summary_results_${sample}_clean.tsv"
    [ -f "$vibrant_table" ] || continue

    awk -v sample="$sample" 'BEGIN{OFS="\t"; FS="\t"} NR==1{for (i=1;i<=NF;i++) {if ($i=="p_v check") col=i}print "DEBUG: p_v_check column is", col > "/dev/stderr"; next}
$col>0 {print sample, $0}' "$vibrant_table" >> "$MERGED_VIBRANT"
    awk -v sample="$sample" 'BEGIN{OFS="\t"; FS="\t"} NR==1{for (i=1;i<=NF;i++) {if ($i=="p_v check") col=i}print "DEBUG: p_v_check column is", col > "/dev/stderr"; next}
$col==0 {print sample, $0}' "$vibrant_table" >> "$MERGED_VIBRANT_NON"
done
