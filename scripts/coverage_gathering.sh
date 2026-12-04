#!/bin/bash
set -euo pipefail

MERGED_VIRAL_CONTIGS="/home/akba/merged_viral_contigs.fasta"
READS_DIR="../../data_3/akba/trimmed/"
OUTPUT_DIR="../../data_3/akba/viral_analysis"
THREADS=8

mkdir -p "$OUTPUT_DIR"

BBWRAP="$(which bbwrap.sh)"

if [ -z "$BBWRAP" ]; then
    echo "ERROR: bbwrap.sh not found in PATH"
    exit 1
fi

echo "Using BBWrap at: $BBWRAP"
echo "Threads: $THREADS"
echo
# ------------------------------------------------------
# Step 2: Build combined coverage matrix
# ------------------------------------------------------

echo "Building combined coverage matrix..."

cd "$OUTPUT_DIR"

# Create master contig list
grep "^>" "$MERGED_VIRAL_CONTIGS" \
| sed 's/>//' \
| sort > all_contigs.txt

# Header
echo -ne "contig" > viral_coverage_matrix.tsv
for sample_dir in */; do
    sample=${sample_dir%/}
    echo -ne "\t$sample" >> viral_coverage_matrix.tsv
done
echo >> viral_coverage_matrix.tsv

# Fill matrix
while read contig; do
    echo -ne "$contig" >> viral_coverage_matrix.tsv

    for sample_dir in */; do
        sample=${sample_dir%/}
        value=$(grep -w "$contig" "$sample/${sample}.coverage.txt" | cut -f2)

        if [ -z "$value" ]; then
            value=0
        fi

        echo -ne "\t$value" >> viral_coverage_matrix.tsv
    done

    echo >> viral_coverage_matrix.tsv
done < all_contigs.txt

echo
echo "Coverage matrix created:"
echo "$OUTPUT_DIR/viral_coverage_matrix.tsv"
echo "Pipeline complete."
