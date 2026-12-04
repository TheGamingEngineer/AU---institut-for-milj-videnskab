#!/bin/bash
set -euo pipefail

MERGED_VIRAL_CONTIGS="../../data_3/akba/merged_viral_contigs.fasta"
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

    # compute coverage per contig
    samtools coverage "$SAMPLE_DIR/mapped.sorted.bam" \
        | tail -n +2 \
        | awk '{print $1"\t"$6"\t"$7}' \
        > "$SAMPLE_DIR/${sample}.coverage.txt"

    echo "Finished sample: $sample"
    echo
done

#-------------------------------------------------
# Step 2: Build combined mean depth matrix (>=50% coverage)
# ------------------------------------------------------

echo "Building combined mean depth matrix..."

cd "$OUTPUT_DIR"

# Master contig list
grep "^>" "$MERGED_VIRAL_CONTIGS" | sed 's/>//' | sort > all_contigs.txt

# Header
echo -ne "contig" > viral_meandepth_matrix.tsv
for sample_dir in */; do
    sample=${sample_dir%/}
    echo -ne "\t$sample" >> viral_meandepth_matrix.tsv
done
echo >> viral_meandepth_matrix.tsv

# Fill matrix
while read contig; do
    echo -ne "$contig" >> viral_meandepth_matrix.tsv

    for sample_dir in */; do
        sample=${sample_dir%/}
        cov_file="$sample/${sample}.coverage.txt"

        if [ ! -f "$cov_file" ]; then
            echo -ne "\t0" >> viral_meandepth_matrix.tsv
            continue
        fi

        # Filter: only use mean depth if breadth >= 50%
        value=$(awk -v c="$contig" '$1==c && $2 >= 50 {print $3}' "$cov_file" || true)

        if [ -z "$value" ]; then
            value=0
        fi

        echo -ne "\t$value" >> viral_meandepth_matrix.tsv
    done

    echo >> viral_meandepth_matrix.tsv
done < all_contigs.txt

echo "Pipeline complete."
echo "Mean depth matrix created:"
echo "$OUTPUT_DIR/viral_meandepth_matrix.tsv"
