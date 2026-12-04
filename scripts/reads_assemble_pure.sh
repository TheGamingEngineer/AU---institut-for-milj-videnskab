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

        # make a subfilder in the output directories
        # OBS: MegaHit makes its own folders to work in based on the output criteria, so I do not make subfolders for it
        mkdir -p "$SPADES_OUTPUT/$sample_name"
        mkdir -p "$POOLED_OUTPUT/$sample_name"

        # run assemblies on samples
        $MEGAHIT -1 "$dedupeR1" -2 "$dedupeR2"  -o "$MEGA_OUTPUT/${sample_name}" --min-contig-len 300 -t 16

        # RNASPAdes
        $SPADES -1 "$dedupeR1" -2 "$dedupeR2"  -o "$SPADES_OUTPUT/${sample_name}" -t 16

        # pooling of assemblies
        POOLED_TEMP="$POOLED_OUTPUT/${sample_name}_pooled_temp.fasta"
        cat "$MEGA_OUTPUT/$sample_name/final.contigs.fa" "$SPADES_OUTPUT/$sample_name/transcripts.fasta" > "$POOLED_TEMP"

        # post-pooling deduplication
        POOLED_RAW="$POOLED_OUTPUT/${sample_name}_pooled_raw.fasta"
        $DEDUPE in="$POOLED_TEMP" out="$POOLED_RAW"

        # clean <300bp contigs out
        POOLED_FINAL="$POOLED_OUTPUT/${sample_name}_pooled.fasta"
        $SEQKIT seq -m 300 "$POOLED_RAW" > "$POOLED_FINAL"

        rm "$POOLED_TEMP"
        rm "$POOLED_RAW"
done

########################################### assembly for pooled samples  ##########################################################################
POOLED_R1="$POOLED_OUTPUT/pooled/pooled_all_samples_R1.fastq.gz"
POOLED_R2="$POOLED_OUTPUT/pooled/pooled_all_samples_R2.fastq.gz"

for sample_dir in "$DEDUP"/*; do
	sample_name=$(basename "$sample_dir")
	R1="$sample_dir/${sample_name}_R1.dedup.fastq.gz"
	R2="$sample_dir/${sample_name}_R2.dedup.fastq.gz"

	cat "$R1" >> "POOLED_R1"
	cat "$R2" >> "POOLED_R2"
done
mkdir -p "$DEDUP/pooled/"

REPAIR_POOL_R1="$DEDUP/pooled/pooled_all_samples_R1_repaired.fastq.gz"
REPAIR_POOL_R2="$DEDUP/pooled/pooled_all_samples_R2_repaired.fastq.gz"
DEDUP_POOL_R1="$DEDUP/pooled/pooled_all_samples_R1_dedup.fastq.gz"
DEDUP_POOL_R2="$DEDUP/pooled/pooled_all_samples_R2_dadup.fastq.gz"

$REPAIR in1="$POOLED_R1" in2="$POOLED_R2" out1="$REPAIR_POOL_R1" out2="$REPAIR_POOL_R2" outs="$DEDUP/pooled/pooled_all_samples_unpaired.fastq.gz"
$CLUMPIFY in1="$REPAIR_POOL_R1" in2="$REPAIR_POOL_R2" out1="$DEDUP_POOL_R1" out2="$DEDUP_POOL_R2" dedupe subs=0

# assembly folders for pooled samples
mkdir -p "$POOLED_OUTPUT/pooled"
mkdir -p "$SPADES_OUTPUT/pooled"
mkdir -p "$TRINITY_OUTPUT/pooled"

# assembly
$MEGAHIT -1 "$DEDUP_POOL_R1" -2 "$DEDUP_POOL_R2" -o "$MEGA_OUTPUT/pooled" --min-contig-len 300 -t 16
$SPADES -1 "$DEDUP_POOL_R1" -2 "$DEDUP_POOL_R2" -o "$SPADES_OUTPUT/pooled" -t 16

POOLED_TEMP="$POOLED_OUTPUT/pooled/pooled_temp.fasta"
POOLED_RAW="$POOLED_OUTPUT/pooled/pooled_raw.fasta"
POOLED_FINAL="$POOLED_OUTPUT/pooled/pooled.fasta"

# pooling assembly files
cat "$MEGA_OUTPUT/pooled/final.contigs.fa" "$SPADES/pooled/transcripts.fasta" > "$POOLED_TEMP"

# post-assembly deduplication
$DEDUPE in="$POOLED_TEMP" out="$POOLED_RAW"
rm "$POOLED_TEMP"

# cleam <300bp contigs out
$SEQKIT seq -m 300 "$POOLED_RAW" > "$POOLED_FINAL"
rm "$POOLED_RAW"
