#!/bin/bash
set -euo pipefail

MERGED_VIRAL_CONTIGS="../../data_3/akba/pooled_true_results/merged_viral_contigs.fasta"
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

# ------------------------------------------------------
# Step 1: Map reads and compute per-sample coverage
# ------------------------------------------------------


for fq1 in $READS_DIR/*_R1_001_trimmed.fastq.gz; do
	sample=$(basename "$fq1" "_R1_001_trimmed.fastq.gz")
	fq2="${READS_DIR}/${sample}_R2_001_trimmed.fastq.gz"
	echo "Processing sample: $sample"
	echo "fq1 = $fq1"
	echo "fq2 = $fq2"

	SAMPLE_DIR="$OUTPUT_DIR/$sample"
	mkdir -p "$SAMPLE_DIR"
	
	out="$SAMPLE_DIR/mapped.sam"
	
	out_bam="$SAMPLE_DIR/mapped.sorted.bam"

	# Mapping
	$BBWRAP ref="$MERGED_VIRAL_CONTIGS" \
        	in1="$fq1" \
        	in2="$fq2" \
        	out="$out" \
        	threads=$THREADS

	# Convert and sort
	samtools view -bS "$out" \
        	| samtools sort -@ $THREADS -o "$out_bam"

	samtools index "$out_bam"
	rm "$out"

	# compute coverage per contig
	samtools coverage "$out_bam" \
        	| tail -n +2 \
        	| awk '{print $1"\t"$6"\t"$7}' \
        	> "$SAMPLE_DIR/${sample}.coverage.txt"

	echo "Finished mapping"
done
