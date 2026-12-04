#!/bin/bash
set -euo pipefail
set -x

# functions
CLUMPIFY="$(which clumpify.sh)"
REPAIR="$(which repair.sh)"
SORTMERNA="$(which sortmerna)"
REFORMAT="$(which reformat.sh)"
BBDUK="$(which bbduk.sh)"


# Base folders
RAWDATA="../../data_3/akba/trimmed"
DEDUP="../../data_3/akba/dedup"
NONE_RRNA="../../data_3/akba/non_rRNA"
RRNA="../../data_3/akba/rRNA"
RRNA_STATS="../../data_3/akba/rRNA_stats"
SORT_WORK="../../data_3/akba/sort_work"

# rRNA-databases to screen against
RRNA_DB="/home/akba/sortmerna_db/smr_v4.3_sensitive_db.fasta"

# Ensure output folder exists
mkdir -p "$DEDUP"
mkdir -p "$NONE_RRNA"
mkdir -p "$RRNA"
mkdir -p "$RRNA_STATS"
mkdir -p "$SORT_WORK"

shopt -s nullglob

# Loop over each CC folder
for R1 in "$RAWDATA"/*_R1_*.fastq.gz; do
        R2="${R1/_R1_/_R2_}"
        [[ -e "$R1" ]] || { echo "No R1 files in $sample_dir"; continue; }
        echo "Found R1 file: $R1"

        sample_name=$(basename "$R1" | sed 's/_R1_.*//')
        echo "Processing sample: $sample_name"

        # Make a subfolder in the output dir
        mkdir -p "$DEDUP/$sample_name"

        REPAIRED_R1="$DEDUP/$sample_name/${sample_name}_R1.repaired.fastq.gz"
        REPAIRED_R2="$DEDUP/$sample_name/${sample_name}_R2.repaired.fastq.gz"

        dedupeR1="$(realpath $DEDUP/$sample_name/${sample_name}_R1.dedup.fastq.gz)"
        dedupeR2="$(realpath $DEDUP/$sample_name/${sample_name}_R2.dedup.fastq.gz)"

        if [[ ! -f "$R1" || ! -f "$R2" ]]; then
                echo "WARNING: missing paired file for $sample_name. SKIPPING!!!"
                continue
        fi

        echo "Repairing reads for $sample_name"
        $REPAIR in1="$R1" in2="$R2" out1="$REPAIRED_R1" out2="$REPAIRED_R2" outs="$DEDUP/$sample_name/unpaired.fastq.gz" overwrite=True

        echo "Deduplicating Paired Reads"
        $CLUMPIFY in1="$REPAIRED_R1" in2="$REPAIRED_R2" out1="$dedupeR1" out2="$dedupeR2" dedupe subs=0
	
	SAMPLE_DIR="$NONE_RRNA/${sample_name}"
	mkdir -p $SAMPLE_DIR
	mkdir -p "$RRNA_STATS/${sample_name}"

	echo "rRNA removal for $sample_name"
	$BBDUK in1="$dedupeR1" in2="$dedupeR2" ref="$RRNA_DB" k=27 hdist=1 outm1="$RRNA/${sample_name}_rRNA_R1.fastq.gz" outm2="$RRNA/${sample_name}_rRNA_R2.fastq.gz" outu1="$SAMPLE_DIR/${sample_name}_non_rRNA_R1.fastq.gz" outu2="$SAMPLE_DIR/${sample_name}_non_rRNA_R2.fastq.gz" stats="$RRNA_STATS/${sample_name}/rrna_stats.txt"

	echo "interleave the "
        $REFORMAT in1="$SAMPLE_DIR/${sample_name}_non_rRNA_R1.fastq.gz" in2="$SAMPLE_DIR/${sample_name}_non_rRNA_R2.fastq.gz" out="$NONE_RRNA/${sample_name}_non_rRNA.fq.gz" interleaved=t
        
done
