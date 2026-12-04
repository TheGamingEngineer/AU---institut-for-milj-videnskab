#!/bin/bash
set -euo pipefail

BAM_DIR="viral_analysis"
OUTPUT="$BAM_DIR/coverage_table.tsv"
TMP_DIR=$(mktemp -d)

# Clean previous output
> "$OUTPUT"

# Get BAM files and sample names
BAMS=($(find "$BAM_DIR" -name "mapped.bam"))
SAMPLES=()

for bam in "${BAMS[@]}"; do
    sample=$(basename $(dirname "$bam"))
    SAMPLES+=("$sample")

    # Extract counts per contig (contig_name mapped_reads)
    samtools idxstats "$bam" | awk '{print $1"\t"$3}' | sort > "$TMP_DIR/$sample.tsv"
done

# Prepare header
echo -e "contig\t${SAMPLES[*]// /\\t}" > "$OUTPUT"

# Merge all sample files by contig using join
# Start with first sample
cp "$TMP_DIR/${SAMPLES[0]}.tsv" "$TMP_DIR/merged.tsv"

for ((i=1;i<${#SAMPLES[@]};i++)); do
    join -1 1 -2 1 -a1 -a2 -e0 -o auto \
        "$TMP_DIR/merged.tsv" \
        "$TMP_DIR/${SAMPLES[i]}.tsv" \
        > "$TMP_DIR/tmp.tsv"
    mv "$TMP_DIR/tmp.tsv" "$TMP_DIR/merged.tsv"
done

# Append merged counts to output
cat "$TMP_DIR/merged.tsv" >> "$OUTPUT"

# Clean up
rm -rf "$TMP_DIR"

echo "Coverage table created: $OUTPUT"
