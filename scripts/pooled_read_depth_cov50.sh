#!/bin/bash
set -euo pipefail

MERGED_VIRAL_CONTIGS="../../pooled_true_results/merged_viral_contigs.fasta"
READS_DIR="../../data_3/akba/trimmed"
OUTPUT_DIR="../../data_3/akba/viral_analysis/pooled"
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

echo "Building combined mean depth matrix..."

cd "$OUTPUT_DIR"

# Master contig list
grep "^>" "$MERGED_VIRAL_CONTIGS" | sed 's/>//' | sort > all_contigs.txt

for matrix in viral_meandepth_matrix.tsv viral_coverage_matrix.tsv viral_readcount_matrix.tsv; do
    echo -ne "contig" > "$matrix"
    for sample_dir in */; do
        sample=${sample_dir%/}
        echo -ne "\t$sample" >> "$matrix"
    done
    echo >> "$matrix"
done

# Fill matrix
while read contig; do
    echo -ne "$contig" >> viral_meandepth_matrix.tsv
    echo -ne "$contig" >> viral_coverage_matrix.tsv
    echo -ne "$contig" >> viral_readcount_matrix.tsv

    for sample_dir in */; do
        sample=${sample_dir%/}
        cov_file="$sample/${sample}.coverage.txt"

        if [ ! -f "$cov_file" ]; then
            value=0
        else
            # Only keep values if breadth >=50%
            value=$(awk -v c="$contig" '$1==c && $2>=50 {print $3}' "$cov_file" || true)
        fi
        echo -ne "\t${value:-0}" >> viral_meandepth_matrix.tsv

        if [ ! -f "$cov_file" ]; then
            value=0
        else
            value=$(awk -v c="$contig" '$1==c && $2>=50 {print $2}' "$cov_file" || true)
        fi
        echo -ne "\t${value:-0}" >> viral_coverage_matrix.tsv

        if [ ! -f "$cov_file" ]; then
            value=0
        else
            value=$(awk -v c="$contig" '$1==c && $2>=50 {print $4}' "$cov_file" || true)
        fi
        echo -ne "\t${value:-0}" >> viral_readcount_matrix.tsv
    done

    echo >> viral_meandepth_matrix.tsv
    echo >> viral_coverage_matrix.tsv
    echo >> viral_readcount_matrix.tsv
done < all_contigs.txt

echo "Pipeline complete."
echo "Matrices created:"
echo "$OUTPUT_DIR/viral_meandepth_matrix.tsv"
echo "$OUTPUT_DIR/viral_coverage_matrix.tsv"
echo "$OUTPUT_DIR/viral_readcount_matrix.tsv"
