#!/bin/bash
set -euo pipefail

BAM_DIR="viral_analysis"
OUTPUT="$BAM_DIR/coverage_table.tsv"
TMP_DIR=$(mktemp -d)

# Find BAMs in deterministic order
mapfile -t BAMS < <(find "$BAM_DIR" -name "mapped.bam" | sort -V)

SAMPLES=()

# Process each BAM once
for bam in "${BAMS[@]}"; do
    sample=$(basename "$(dirname "$bam")")
    SAMPLES+=("$sample")

    echo "Processing $sample"

    samtools idxstats "$bam" \
    | awk '$1 != "*" {print $1 "\t" $3}' \
    | sort -k1,1 \
    > "$TMP_DIR/$sample.tsv"
done

# Write header
echo -e "contig\t${SAMPLES[*]// /\\t}" > "$OUTPUT"

# Merge per-sample tables
cp "$TMP_DIR/${SAMPLES[0]}.tsv" "$TMP_DIR/merged.tsv"

for ((i=1;i<${#SAMPLES[@]};i++)); do
    join -1 1 -2 1 -a1 -a2 -e0 -o auto \
        "$TMP_DIR/merged.tsv" \
        "$TMP_DIR/${SAMPLES[i]}.tsv" \
        > "$TMP_DIR/tmp.tsv"
    mv "$TMP_DIR/tmp.tsv" "$TMP_DIR/merged.tsv"
done

# Append merged table
cat "$TMP_DIR/merged.tsv" >> "$OUTPUT"

rm -rf "$TMP_DIR"

echo "Coverage table created: $OUTPUT"
