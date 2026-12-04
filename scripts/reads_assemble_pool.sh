#!/bin/bash
set -euo pipefail
set -x


# functions
CLUMPIFY=$(which clumpify.sh)
MEGAHIT=$(which megahit)
SPADES=$(which rnaspades)
DEDUPE=$(which dedupe.sh)
SEQKIT=$(which seqkit)
REPAIR=$(which repair.sh)


echo "Using Megahit at: $MEGAHIT"
echo "Using RNASPAdes at: $SPADES"
echo "Using Dedupe at: $DEDUPE"
echo "Using seqkit at: $SEQKIT"
echo "using repair.sh at: $REPAIR"
echo "using clumpify.sh at: $CLUMPIFY"


# Base folders
RAWDATA="../../data_3/akba/trimmed"
MEGA_OUTPUT="../../data_3/akba/megahit_2"
SPADES_OUTPUT="../../data_3/akba/spades_2"
TRINITY_OUTPUT="../../data_3/akba/trinity_2"
POOLED_OUTPUT="../../data_3/akba/pooled_assembly_2"
REPAIRED="../../data_3/akba/pre_assembly_repairs_2"
DEDUP="../../data_3/akba/dedup_2"

# make the output
mkdir -p "$MEGA_OUTPUT"
mkdir -p "$SPADES_OUTPUT"
mkdir -p "$POOLED_OUTPUT"
mkdir -p "$REPAIRED"
mkdir -p "$TRINITY_OUTPUT"
mkdir -p "$DEDUP"

########################################### assembly for pooled samples  ##########################################################################
mkdir -p "$DEDUP/pooled/"
mkdir -p "$POOLED_OUTPUT/pooled"
mkdir -p "$SPADES_OUTPUT/pooled"

POOLED_R1="$POOLED_OUTPUT/pooled/pooled_all_samples_R1.fastq.gz"
POOLED_R2="$POOLED_OUTPUT/pooled/pooled_all_samples_R2.fastq.gz"

for sample_dir in "$DEDUP"/*; do
	[[ $(basename "$sample_dir") == "pooled" ]] && continue

	sample_name=$(basename "$sample_dir")
	R1="$sample_dir/${sample_name}_R1.dedup.fastq.gz"
	R2="$sample_dir/${sample_name}_R2.dedup.fastq.gz"

	cat "$R1" >> "$POOLED_R1"
	cat "$R2" >> "$POOLED_R2"
done

REPAIR_POOL_R1="$DEDUP/pooled/pooled_all_samples_R1_repaired.fastq.gz"
REPAIR_POOL_R2="$DEDUP/pooled/pooled_all_samples_R2_repaired.fastq.gz"
DEDUP_POOL_R1="$DEDUP/pooled/pooled_all_samples_R1_dedup.fastq.gz"
DEDUP_POOL_R2="$DEDUP/pooled/pooled_all_samples_R2_dedup.fastq.gz"

$REPAIR in1="$POOLED_R1" in2="$POOLED_R2" out1="$REPAIR_POOL_R1" out2="$REPAIR_POOL_R2" outs="$DEDUP/pooled/pooled_all_samples_unpaired.fastq.gz"
$CLUMPIFY in1="$REPAIR_POOL_R1" in2="$REPAIR_POOL_R2" out1="$DEDUP_POOL_R1" out2="$DEDUP_POOL_R2" dedupe subs=0

# assembly
$MEGAHIT -1 "$DEDUP_POOL_R1" -2 "$DEDUP_POOL_R2" -o "$MEGA_OUTPUT/pooled" --min-contig-len 300 -t 16
$SPADES -1 "$DEDUP_POOL_R1" -2 "$DEDUP_POOL_R2" -o "$SPADES_OUTPUT/pooled" -t 16

POOLED_TEMP="$POOLED_OUTPUT/pooled/pooled_temp.fasta"
POOLED_RAW="$POOLED_OUTPUT/pooled/pooled_raw.fasta"
POOLED_FINAL="$POOLED_OUTPUT/pooled/pooled.fasta"

# pooling assembly files
cat "$MEGA_OUTPUT/pooled/final.contigs.fa" "$SPADES_OUTPUT/pooled/transcripts.fasta" > "$POOLED_TEMP"

# post-assembly deduplication
$DEDUPE in="$POOLED_TEMP" out="$POOLED_RAW"
rm "$POOLED_TEMP"

# clean <300bp contigs out
$SEQKIT seq -m 300 "$POOLED_RAW" > "$POOLED_FINAL"
rm "$POOLED_RAW"
