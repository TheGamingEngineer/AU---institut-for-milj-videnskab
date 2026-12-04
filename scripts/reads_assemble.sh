#!/bin/bash
set -euo pipefail

# functions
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


# Base folders
RAWDATA="../../data_3/akba/non_rRNA"
MEGA_OUTPUT="../../data_3/akba/megahit"
SPADES_OUTPUT="../../data_3/akba/spades"
TRINITY_OUTPUT="../../data_3/akba/trinity"
POOLED_OUTPUT="../../data_3/akba/pooled_assembly"
REPAIRED="../../data_3/akba/pre_assembly_repairs"

# make the output
mkdir -p "$MEGA_OUTPUT"
mkdir -p "$SPADES_OUTPUT"
mkdir -p "$POOLED_OUTPUT"
mkdir -p "$REPAIRED"
mkdir -p "$TRINITY_OUTPUT"

# loop over all trimmed samples
for r1 in "$RAWDATA"/*_non_rRNA.fq.gz; do
        sample_name=$(basename "$r1" _non_rRNA.fq.gz)
        echo "Processing sample: $sample_name"

        # make a subfilder in the output directories
        # OBS: MegaHit makes its own folders to work in based on the output criteria, so I do not make subfolders for it
        mkdir -p "$SPADES_OUTPUT/$sample_name"
        mkdir -p "$POOLED_OUTPUT/$sample_name"

        # run assemblies on samples
        $MEGAHIT -r "$r1" -o "$MEGA_OUTPUT/${sample_name}" --min-contig-len 300 -t 16


        # RNASPAdes cant take simpleton sequences that can arise form SortMeRNAz
        # so that needs to be repaired out of the file before usage.
        read_count=$(zcat "$r1" | awk 'END {print NR/4}')
        if ((read_count % 2 != 0 )); then
           echo "Repairing $r1 due to odd read count"

           repaired="$REPAIRED/${sample_name}_interleaved.fq.gz"
           singletons="$REPAIRED/${sample_name}_singletons.fq.gz"

           $REPAIR in="$r1" out="$repaired" outs="$singletons" overwrite=true

           spades_input="$repaired"
        else
           echo "No repairs needed for $r1"
           spades_input="$r1"
        fi

        $SPADES --12 "$spades_input" -o "$SPADES_OUTPUT/${sample_name}" -t 16

	# short deleaving the samples specificly for Trinity: 
	LEFT="$REPAIRED/${sample_name}_R1.fq.gz"
	RIGHT="$REPAIRED/${sample_name}_R2.fq.gz"

	$REPAIR in="$spades_input" out1="$LEFT" out2="$RIGHT" overwrite=true

        # pooling of assemblies
        POOLED_TEMP="$POOLED_OUTPUT/${sample_name}_pooled_temp.fasta"
        cat "$MEGA_OUTPUT/$sample_name/final.contigs.fa" "$SPADES_OUTPUT/$sample_name/transcripts.fasta" > "$POOLED_OUTPUT/${sample_name}_pooled_temp.fasta"

        # post-pooling deduplication
        POOLED_RAW="$POOLED_OUTPUT/${sample_name}_pooled_raw.fasta"
        $DEDUPE in="$POOLED_OUTPUT/${sample_name}_pooled_temp.fasta" out="$POOLED_OUTPUT/${sample_name}_pooled_raw.fasta"


        # clean <300bp contigs out
        POOLED_FINAL="$POOLED_OUTPUT/${sample_name}_pooled.fasta"
        $SEQKIT seq -m 300 "$POOLED_OUTPUT/${sample_name}_pooled_raw.fasta" > "$POOLED_OUTPUT/${sample_name}_pooled.fasta"

        rm "$POOLED_OUTPUT/${sample_name}_pooled_temp.fasta"
        rm "$POOLED_OUTPUT/${sample_name}_pooled_raw.fasta"
done

