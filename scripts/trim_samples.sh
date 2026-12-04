#!/bin/bash
set -euo pipefail
shopt -s nullglob


# Base folders
RAWDATA="../../data_3/akba/Villum_2022_Feb_rawdata"
ADAPTERS="../../data_3/akba/adapters"
OUTPUT="../../data_3/akba/trimmed"

mkdir -p "$OUTPUT"

# Loop over each subfolder (CC[n])
for sample_dir in "$RAWDATA"/CC*; do
    for R1 in "$sample_dir"/*_R1_001.fastq.gz; do
    	sample_name=$(basename "$R1" _R1_001.fastq.gz)
    	echo "Processing sample: $sample_name"

    	R2="${R1/_R1_/_R2_}"
	
    	out_R1="$OUTPUT/${sample_name}_R1_001_trimmed.fastq.gz"
    	out_R2="$OUTPUT/${sample_name}_R2_001_trimmed.fastq.gz"

        adapter_R1="$ADAPTERS/${sample_name}_R1_001.fastq.gz.fasta"
        adapter_R2="$ADAPTERS/${sample_name}_R2_001.fastq.gz.fasta"

   	if [[ -s "$adapter_R1" && -s "$adapter_R2" ]]; then
        	cutadapt -q 20 --minimum-length 50 --pair-filter=both -a file:"$adapter_R1" -A file:"$adapter_R2" -o "$out_R1" -p "$out_R2" "$R1" "$R2"
	elif [[ -s "$adapter_R1" ]]; then
		cutadapt -q 20 --minimum-length 50 --pair-filter=both -a file:"$adapter_R1" -o "$out_R1" -p "$out_R2" "$R1" "$R2"
	elif [[ -s "$adapter_R2" ]]; then
		cutadapt -q 20 --minimum-length 50 --pair-filter=both -A file:"$adapter_R2" -o "$out_R1" -p "$out_R2" "$R1" "$R2"
	else
        	cutadapt -q 20 --minimum-length 50 --pair-filter=both -o "$out_R1" -p "$out_R2" "$R1" "$R2"
    	fi
    done
done
