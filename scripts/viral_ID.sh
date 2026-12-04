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
    
    
    # run VirSorter on min. length 1000 to minimize risk of false positives
    $VIRSORTER run -w $OUTPUT/$sample -i $fasta --min-length 1000 --threads 4 all
    mkdir -p "$OUTPUT/$sample"

    # Clean FASTA: line breaks + header spaces
    $SEQKIT seq -w 0 "$fasta" | sed 's/ /_/g' > "$OUTPUT/$sample/${sample}_clean.fasta"

    # Run PalmScan on cleaned FASTA
    $PALMSCAN -i "$OUTPUT/$sample/${sample}_clean.fasta" \
              -o "$OUTPUT/$sample/palmscan_${sample}_output.tsv"
    
    # run DVF on min. length 500 for adequate prediction accuracy
    #python $DVF -i $fasta -o $OUTPUT/dvf_${sample}_output.tsv -l 500 -c 4
    
done

### VirSorter2 table merge and filter on score<3 (likely or confidently viral)
MERGED="$OUTPUT/merged_VirSorter2_viral.tsv"
MERGED_NON="$OUTPUT/merged_VirSorter2_non_viral.tsv"

# header
echo -e "sample\tcontig_id\tcategory\tscore\tlength\tother_columns..." > "$MERGED"
echo -e "sample\tcontig_id\tcategory\tscore\tlength\tother_columns..." > "$MERGED_NON"


# loop over all per-sample VirSorter2 outputs
for f in $OUTPUT/*/final-viral-combined.tsv; do
    sample=$(basename $(dirname "$f"))
    # skip header of individual file and add sample column
    tail -n +2 "$f" | awk -v sample="$sample" 'BEGIN{OFS="\t"} $4<3 {print sample, $0}' >> "$MERGED"
    tail -n +2 "$f" | awk -v sample="$sample" 'BEGIN{OFS="\t"} $4>=3 {print sample, $0}' >> "$MERGED_NON"
done


### palmScan table merger and filter on score<0.6
MERGED_PS="$OUTPUT/merged_palmScan_viral.tsv"
MERGED_PS_NON="$OUTPUT/merged_palmscan_non_viral.tsv"

echo -e "sample\tcontig_id\tRdRP_start\tRdRP_end\tscore" > "$MERGED_PS"
echo -e "sample\tcontig_id\tRdRP_start\tRdRP_end\tscore" > "$MERGED_PS_NON"

for f in $OUTPUT/*/palmscan_*_output.tsv; do
    sample=$(basename $(dirname "$f"))
    tail -n +2 "$f" | awk -v sample="$sample" 'BEGIN{OFS="\t"} $5>=0.6 {print sample, $0}' >> "$MERGED_PS"
    tail -n +2 "$f" | awk -v sample="$sample" 'BEGIN{OFS="\t"} $5<0.6 {print sample, $0}' >> "$MERGED_PS_NON"
done

### DVF table merger and filter score<0.9
#MERGED_DVF="$OUTPUT/merged_DVF_viral.tsv"
#MERGED_DVF_NON="$OUTPUT/merged_DVF_non_viral.tsv"

#echo -e "sample\tcontig_id\tscore\tp_value" > "$MERGED_DVF"
#echo -e "sample\tcontig_id\tscore\tp_value" > "$MERGED_DVF_NON"

#for f in $OUTPUT/*/dvf_*_output.tsv; do
#    sample=$(basename $(dirname "$f"))
#    tail -n +2 "$f" | awk -v sample="$sample" 'BEGIN{OFS="\t"} $3>=0.9 {print sample, $0}' >> "$MERGED_DVF"
#    tail -n +2 "$f" | awk -v sample="$sample" 'BEGIN{OFS="\t"} $3<0.9 {print sample, $0}' >> "$MERGED_DVF_NON"
#done

