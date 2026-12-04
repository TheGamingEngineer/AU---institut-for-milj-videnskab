#!/bin/bash
set -euo pipefail

# functions
BBDUK="/software/anaconda3/envs/mt_py3/bin/bbduk.sh"

# Base folders
RAWDATA="../../data_3/akba/trimmed"
DEDUP="../../data_3/akba/dedup"
NONE_RRNA="../../data_3/akba/non_rRNA"
RRNA="../../data_3/akba/rRNA"
RRNA_STATS="../../data_3/akba/rRNA_stats"

# Ensure output folder exists
mkdir -p "$DEDUP"
mkdir -p "$NONE_RRNA"
mkdir -p "$RRNA"
mkdir -p "$RRNA_STATS"

# Loop over each CC folder
for R1 in "$RAWDATA"/*_R1_*.fastq.gz; do
	R2="${R1/_R1_/_R2_}"
	
	sample_name=$(basename "$R1" | sed 's/_R1_.*//')
	echo "Processing sample: $sample_name"
	
	mkdir -p "$DEDUP/$sample_name" "$RRNA_STATS/$sample_name"

	dedupeR1="$DEDUP/$sample_name/${sample_name}_R1.dedup.fastq.gz"
	dedupeR2="$DEDUP/$sample_name/${sample_name}_R2.dedup.fastq.gz"

	if [[ ! -f "$dedupeR1" || ! -f "$dedupeR2" ]]; then
		echo "WARNING: missing paired file for $sample_name. SKIPPING!!!"
		continue
	fi
	
	
	echo "rRNA removal for $sample_name"
	$BBDUK in1="$dedupeR1" in2="$dedupeR2" ref=/home/akba/combined_rRNA_only.fa outm1="$RRNA/${sample_name}_rRNA_R1.fastq.gz" outm2="$RRNA/${sample_name}_rRNA_R2.fastq.gz" outu1="$NONE_RRNA/${sample_name}_non_rRNA_R1.fastq.gz" outu2="$NONE_RRNA/${sample_name}_non_rRNA_R2.fastq.gz" k=31 hdist=1 stats="$RRNA_STATS/$sample_name/rrna_stats.txt"
	
done
