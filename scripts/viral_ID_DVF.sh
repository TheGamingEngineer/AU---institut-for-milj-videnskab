#!/bin/bash

# folders
RAWDATA="../../data_3/akba/pooled_assembly"
OUTPUT="../../data_3/akba/Viral_ID"

mkdir -p "$OUTPUT"

# functions
VIRSORTER="/home/akba/.conda/envs/IPAC/bin/virsorter"
PALMSCAN="/home/akba/tools/palmscan/bin/palmscan2"
DVF="/home/akba/tools/DeepVirFinder/dvf.py"
SEQKIT="/usr/local/bin/seqkit"

for fasta in $RAWDATA/*_pooled.fasta; do
    sample=$(basename "$fasta" _pooled.fasta)
    

    mkdir -p "$OUTPUT/$sample"
    
    # run DVF on min. length 500 for adequate prediction accuracy
    python $DVF -i $fasta -o $OUTPUT/dvf_${sample}_output.tsv -l 500 -c 4
    
done

### DVF table merger and filter score<0.9
MERGED_DVF="$OUTPUT/merged_DVF_viral.tsv"
MERGED_DVF_NON="$OUTPUT/merged_DVF_non_viral.tsv"

echo -e "sample\tcontig_id\tscore\tp_value" > "$MERGED_DVF"
echo -e "sample\tcontig_id\tscore\tp_value" > "$MERGED_DVF_NON"

for f in $OUTPUT/*/dvf_*_output.tsv; do
    sample=$(basename $(dirname "$f"))
    tail -n +2 "$f" | awk -v sample="$sample" 'BEGIN{OFS="\t"} $3>=0.9 {print sample, $0}' >> "$MERGED_DVF"
    tail -n +2 "$f" | awk -v sample="$sample" 'BEGIN{OFS="\t"} $3<0.9 {print sample, $0}' >> "$MERGED_DVF_NON"
done


