#!/bin/bash
set -euo pipefail

############################
# Locate tools
############################
CLUMPIFY="$(which clumpify.sh)"
REPAIR="$(which repair.sh)"
SORTMERNA="$(which sortmerna)"
REALPATH="$(which realpath)"

############################
# Base folders
############################
RAWDATA="../../data_3/akba/trimmed"
DEDUP="../../data_3/akba/dedup"
NONE_RRNA="../../data_3/akba/non_rRNA"
RRNA="../../data_3/akba/rRNA"
RRNA_STATS="../../data_3/akba/rRNA_stats"
SORT_WORK="../../data_3/akba/sort_work"

############################
# rRNA databases (ALL AT ONCE)
############################
RRNA_DB=(
  "/software/sortmerna-1.99-beta-linux-64bit/rRNA_databases/silva_bac_16s_database_id85.fasta"
  "/software/sortmerna-1.99-beta-linux-64bit/rRNA_databases/silva_bac_23s_database_id98.fasta"
  "/software/sortmerna-1.99-beta-linux-64bit/rRNA_databases/silva_euk_18s_database_id95.fasta"
  "/software/sortmerna-1.99-beta-linux-64bit/rRNA_databases/silva_euk_28s_database_id98.fasta"
  "/software/sortmerna-1.99-beta-linux-64bit/rRNA_databases/silva_arc_16s_database_id95.fasta"
  "/software/sortmerna-1.99-beta-linux-64bit/rRNA_databases/silva_arc_23s_database_id98.fasta"
)

############################
# Create base output dirs
############################
mkdir -p "$DEDUP" "$NONE_RRNA" "$RRNA" "$RRNA_STATS" "$SORT_WORK"

shopt -s nullglob

############################
# Main loop
############################
for R1 in "$RAWDATA"/*_R1_*.fastq.gz; do
    R2="${R1/_R1_/_R2_}"

    [[ -f "$R2" ]] || {
        echo "WARNING: missing R2 for $R1 – skipping"
        continue
    }

    sample_name=$(basename "$R1" | sed 's/_R1_.*//')
    echo "======================================"
    echo "Processing sample: $sample_name"
    echo "======================================"

    SAMPLE_DEDUP="$DEDUP/$sample_name"
    SAMPLE_WORK="$SORT_WORK/$sample_name"

    mkdir -p "$SAMPLE_DEDUP"
    rm -rf "$SAMPLE_WORK"
    mkdir -p "$SAMPLE_WORK"

    ############################
    # Repair
    ############################
    REPAIRED_R1="$SAMPLE_DEDUP/${sample_name}_R1.repaired.fastq.gz"
    REPAIRED_R2="$SAMPLE_DEDUP/${sample_name}_R2.repaired.fastq.gz"

    echo "Repairing reads..."
    "$REPAIR" \
        in1="$R1" \
        in2="$R2" \
        out1="$REPAIRED_R1" \
        out2="$REPAIRED_R2" \
        outs="$SAMPLE_DEDUP/unpaired.fastq.gz" \
        overwrite=True

    ############################
    # Deduplicate
    ############################
    DEDUPE_R1="$SAMPLE_DEDUP/${sample_name}_R1.dedup.fastq.gz"
    DEDUPE_R2="$SAMPLE_DEDUP/${sample_name}_R2.dedup.fastq.gz"

    echo "Deduplicating reads..."
    "$CLUMPIFY" \
        in1="$REPAIRED_R1" \
        in2="$REPAIRED_R2" \
        out1="$DEDUPE_R1" \
        out2="$DEDUPE_R2" \
        dedupe subs=0

    ############################
    # Unzip for SortMeRNA
    ############################
    DEDUP_R1_UNZ="$SAMPLE_DEDUP/${sample_name}_R1.dedup.fastq"
    DEDUP_R2_UNZ="$SAMPLE_DEDUP/${sample_name}_R2.dedup.fastq"

    gunzip -c "$DEDUPE_R1" > "$DEDUP_R1_UNZ"
    gunzip -c "$DEDUPE_R2" > "$DEDUP_R2_UNZ"

    ############################
    # Build ref args
    ############################
    REF_ARGS=()
    for db in "${RRNA_DB[@]}"; do
        REF_ARGS+=(--ref "$("$REALPATH" "$db")")
    done

    ############################
    # SortMeRNA (SINGLE RUN)
    ############################
    echo "Running SortMeRNA..."
    "$SORTMERNA" \
        "${REF_ARGS[@]}" \
        --reads "$("$REALPATH" "$DEDUP_R1_UNZ")" \
        --reads "$("$REALPATH" "$DEDUP_R2_UNZ")" \
        --paired_in \
        --fastx \
        --aligned "$RRNA/${sample_name}_rRNA" \
        --other "$NONE_RRNA/${sample_name}_non_rRNA" \
        --workdir "$("$REALPATH" "$SAMPLE_WORK")" \
        --threads 2 \
        2>&1 | tee "$SAMPLE_WORK/sortmerna.log"

    ############################
    # Cleanup
    ############################
    rm -f "$DEDUP_R1_UNZ" "$DEDUP_R2_UNZ"

    echo "Finished sample: $sample_name"
done

