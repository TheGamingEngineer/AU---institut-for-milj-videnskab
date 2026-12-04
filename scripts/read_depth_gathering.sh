#!/bin/bash
set -euo pipefail

BASE_DIR="../../data_3/akba/viral_analysis"
OUTPUT_DIR="$BASE_DIR/meandepth_matrix"
mkdir -p "$OUTPUT_DIR"

# Find alle CC-mapper
CC_DIRS=$(find "$BASE_DIR" -maxdepth 1 -type d -name "CCZB1_CC*")

# Lav header for matrix
echo -ne "contig" > "$OUTPUT_DIR/meandepth_matrix.tsv"
for cc in $CC_DIRS; do
    sample=$(basename "$cc")
    echo -ne "\t$sample" >> "$OUTPUT_DIR/meandepth_matrix.tsv"
done
echo >> "$OUTPUT_DIR/meandepth_matrix.tsv"

# Saml alle unikke contigs
contig_list="$OUTPUT_DIR/unique_contigs.txt"
rm -f "$contig_list"
for cc in $CC_DIRS; do
    bam=$(find "$cc" -maxdepth 1 -type f -name "*mapped.sorted.bam")
    if [ -f "$bam" ]; then
        samtools coverage "$bam" | tail -n +2 | cut -f1 >> "$contig_list"
    fi
done
sort -u "$contig_list" > "$OUTPUT_DIR/unique_contigs.txt"

# Fyld matrix med meandepth, filtreret på >=50% coverage
while read contig; do
    echo -ne "$contig" >> "$OUTPUT_DIR/meandepth_matrix.tsv"
    for cc in $CC_DIRS; do
        bam=$(find "$cc" -maxdepth 1 -type f -name "*mapped.sorted.bam")
        if [ -f "$bam" ]; then
            # Brug awk for at finde rækker med match og coverage >=50
            value=$(samtools coverage "$bam" \
                | awk -v c="$contig" 'NR>1 && $1==c && $6>=50 {print $7}')
            if [ -z "$value" ]; then
                value=0
            fi
        else
            value=0
        fi
        echo -ne "\t$value" >> "$OUTPUT_DIR/meandepth_matrix.tsv"
    done
    echo >> "$OUTPUT_DIR/meandepth_matrix.tsv"
done < "$OUTPUT_DIR/unique_contigs.txt"

echo "Meandepth matrix created at $OUTPUT_DIR/meandepth_matrix.tsv"
