#!/bin/bash
set -euo pipefail

MERGED_VIRAL_CONTIGS=$(realpath ../../data_3/akba/pooled_results/merged_viral_contigs.fasta)
READS_DIR="../../data_3/akba/trimmed/"
OUTPUT_DIR="../../data_3/akba/viral_analysis"
THREADS=8

#-------------------------------------------------
# Step 2: Build combined coverage matrix
# ------------------------------------------------------

echo "Building combined coverage matrix..."

cd "$OUTPUT_DIR"

# Create master contig list
grep "^>" "$MERGED_VIRAL_CONTIGS" \
| sed 's/>//' \
| cut -d'|' -f2 \
| sort -u  > all_contigs_cov_count.txt

# Header
echo -ne "contig" > viral_readcount_matrix.tsv
for sample_dir in */; do
    sample=${sample_dir%/}
    echo -ne "\t$sample" >> viral_readcount_matrix.tsv
done
echo >> viral_readcount_matrix.tsv



# Fill matrix
while read contig; do
    echo -ne "$contig" >> viral_readcount_matrix.tsv

    for sample_dir in */; do
        sample=${sample_dir%/}
	if [ ! -f "$sample/${sample}.readcount.txt" ]; then
        	echo "Skipping $sample (no readcount file)"
       		continue
    	fi
        value=$(grep -w "$contig" "$sample/${sample}.readcount.txt" 2>/dev/null | cut -f2 || true)

        if [ -z "$value" ]; then
            value=0
        fi

        echo -ne "\t$value" >> viral_readcount_matrix.tsv
    done

    echo >> viral_readcount_matrix.tsv
done < all_contigs_cov_count.txt

echo "Pipeline complete."
echo "Readcount matrix created:"
echo "$OUTPUT_DIR/viral_readcount_matrix.tsv"
