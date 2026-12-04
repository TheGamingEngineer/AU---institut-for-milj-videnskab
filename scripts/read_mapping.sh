#!/bin/bash
set -euo pipefail

MERGED_VIRAL_CONTIGS="merged_viral_contigs.fasta"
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
# Step 1: Map reads and compute per-sample coverage
# ------------------------------------------------------

for fq1 in "$READS_DIR"/*_R1_001_trimmed.fastq.gz; do
    sample=$(basename "$fq1" _R1_001_trimmed.fastq.gz)
    fq2="${READS_DIR}/${sample}_R2_001_trimmed.fastq.gz"

    echo "Processing sample: $sample"

    SAMPLE_DIR="$OUTPUT_DIR/$sample"
    mkdir -p "$SAMPLE_DIR"

    # Mapping
    $BBWRAP ref="$MERGED_VIRAL_CONTIGS" \
            in1="$fq1" in2="$fq2" \
            out="$SAMPLE_DIR/mapped.sam" \
            threads=$THREADS

    # Convert and sort
    samtools view -bS "$SAMPLE_DIR/mapped.sam" \
        | samtools sort -@ $THREADS -o "$SAMPLE_DIR/mapped.sorted.bam"

    samtools index "$SAMPLE_DIR/mapped.sorted.bam"
    rm "$SAMPLE_DIR/mapped.sam"

    # compute coverage count per contig
    samtools idxstats "$SAMPLE_DIR/mapped.sorted.bam" \
      | cut -f1,3 \
      >  "$SAMPLE_DIR/${sample}.readcount.txt"
    

    echo "Finished sample: $sample"
    echo
done

#-------------------------------------------------
# Step 2: Build combined coverage matrix
# ------------------------------------------------------

echo "Building combined coverage matrix..."

cd "$OUTPUT_DIR"

# Create master contig list
grep "^>" "$MERGED_VIRAL_CONTIGS" \
| sed 's/>//' \
| sort > all_contigs_cov_count.txt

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

