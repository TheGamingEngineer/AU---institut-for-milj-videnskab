#!/bin/bash

# -----------------------------
# Configuration
# -----------------------------
RAWDATA="../../data_3/akba/pooled_assembly"
OUTPUT="../../data_3/akba/Viral_ID"

mkdir -p "$OUTPUT"

# Tools (assumes installed in virsorter2_env)
VIRSORTER="$CONDA_PREFIX/bin/virsorter"
PALMSCAN="$CONDA_PREFIX/bin/palmscan2"
SEQKIT="$CONDA_PREFIX/bin/seqkit"

# -----------------------------
# Loop over each sample
# -----------------------------
for fasta in "$RAWDATA"/*_pooled.fasta; do
    [ -f "$fasta" ] || continue
    sample=$(basename "$fasta" _pooled.fasta)
    echo "Processing sample: $sample"

    SAMPLE_OUT="$OUTPUT/$sample"
    mkdir -p "$SAMPLE_OUT"

    # -----------------------------
    # Run VirSorter2 (with -i)
    # -----------------------------
    $VIRSORTER run \
        -w "$SAMPLE_OUT" \
        -i "$fasta" \
        --min-length 1000 \
        --threads 4 \
        all

    # -----------------------------
    # Clean FASTA for PalmScan
    # -----------------------------
    CLEAN_FASTA="$SAMPLE_OUT/${sample}_clean.fasta"
    $SEQKIT seq -w 0 "$fasta" \
        | sed 's/ /_/g' \
        | sed 's/[^[:alnum:]_.>]/_/g' \
        | awk '/^>/{print;next}{if(length($0)>0) print}' \
        > "$CLEAN_FASTA"

    # -----------------------------
    # Run PalmScan
    # -----------------------------
    $PALMSCAN -i "$CLEAN_FASTA" \
              -o "$SAMPLE_OUT/palmscan_${sample}_output.tsv"

done

# -----------------------------
# Merge VirSorter2 outputs
# -----------------------------
MERGED="$OUTPUT/merged_VirSorter2_viral.tsv"
MERGED_NON="$OUTPUT/merged_VirSorter2_non_viral.tsv"

echo -e "sample\tcontig_id\tcategory\tscore\tlength\tother_columns..." > "$MERGED"
echo -e "sample\tcontig_id\tcategory\tscore\tlength\tother_columns..." > "$MERGED_NON"

for f in "$OUTPUT"/*/final-viral-combined.tsv; do
    [ -f "$f" ] || continue
    sample=$(basename "$(dirname "$f")")
    tail -n +2 "$f" | awk -v sample="$sample" 'BEGIN{OFS="\t"} $4<3 {print sample, $0}' >> "$MERGED"
    tail -n +2 "$f" | awk -v sample="$sample" 'BEGIN{OFS="\t"} $4>=3 {print sample, $0}' >> "$MERGED_NON"
done

# -----------------------------
# Merge PalmScan outputs
# -----------------------------
MERGED_PS="$OUTPUT/merged_palmScan_viral.tsv"
MERGED_PS_NON="$OUTPUT/merged_palmScan_non_viral.tsv"

echo -e "sample\tcontig_id\tRdRP_start\tRdRP_end\tscore" > "$MERGED_PS"
echo -e "sample\tcontig_id\tRdRP_start\tRdRP_end\tscore" > "$MERGED_PS_NON"

for f in "$OUTPUT"/*/palmscan_*_output.tsv; do
    [ -f "$f" ] || continue
    sample=$(basename "$(dirname "$f")")
    tail -n +2 "$f" | awk -v sample="$sample" 'BEGIN{OFS="\t"} $5>=0.6 {print sample, $0}' >> "$MERGED_PS"
    tail -n +2 "$f" | awk -v sample="$sample" 'BEGIN{OFS="\t"} $5<0.6 {print sample, $0}' >> "$MERGED_PS_NON"
done

echo "Viral ID processing complete!"

