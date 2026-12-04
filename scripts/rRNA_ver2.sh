#!/bin/bash
set -euo pipefail

SORTMERNA="/software/anaconda3/envs/mt_py3/bin/sortmerna"
RRNA_DB=(
  "/software/sortmerna-1.99-beta-linux-64bit/rRNA_databases/silva-bac-16s-database-id85.fasta"
  "/software/sortmerna-1.99-beta-linux-64bit/rRNA_databases/silva-bac-23s-database-id98.fasta"
  "/software/sortmerna-1.99-beta-linux-64bit/rRNA_databases/silva-euk-18s-database-id95.fasta"
  "/software/sortmerna-1.99-beta-linux-64bit/rRNA_databases/silva-euk-28s-database-id98.fasta"
  "/software/sortmerna-1.99-beta-linux-64bit/rRNA_databases/silva-arc-16s-database-id95.fasta"
  "/software/sortmerna-1.99-beta-linux-64bit/rRNA_databases/silva-arc-23s-database-id98.fasta"
)
REF_ARGS=()
for db in "${RRNA_DB[@]}"; do
  REF_ARGS+=(--ref "$db")
done

DEDUP="../../data_3/akba/dedup"
RRNA="../../data_3/akba/rRNA"
NON_RRNA="../../data_3/akba/non_rRNA"
SORT_WORK="../../data_3/akba/sort_work"
LOGS="../../data_3/akba/logs"
THREADS=8

mkdir -p "$RRNA" "$NON_RRNA" "$SORT_WORK" "$LOGS"

# Example: hardcoded commands for a few samples
SAMPLES=("CCZB1_CC13_S1" "CCZB1_CC14_S2" "CCZB1_CC15_S3","CCZB1_CC16_S4","CCZB1_CC17_S5","CCZB1_CC18_S6","CCZB1_CC19_S7","CCZB1_CC20_S8","CCZB1_CC21_S9","CCZB1_CC22_S10","CCZB1_CC23_S11","CCZB1_CC24_S12","CCZB1_CC25_S13","CCZB1_CC26_S14","CCZB1_CC27_S15","CCZB1_CC28_S16","CCZB1_CC29_S17","CCZB1_CC30_S18","CCZB1_CC31_S19","CCZB1_CC32_S20","CCZB1_CC33_S21")  # add all samples here

for sample in "${SAMPLES[@]}"; do
  R1="$DEDUP/$sample/${sample}_R1.dedup.fastq.gz"
  R2="$DEDUP/$sample/${sample}_R2.dedup.fastq.gz"
  WORKDIR="$SORT_WORK/$sample"

  # Remove stale kvdb
  if [[ -d "$WORKDIR/kvdb" ]]; then
    echo "Removing stale kvdb for $sample"
    rm -rf "$WORKDIR/kvdb"
  fi
  mkdir -p "$WORKDIR"

  echo "Running SortMeRNA on $sample"
  "$SORTMERNA" "${REF_ARGS[@]}" \
    --reads "$R1" --reads "$R2" --paired_in --fastx \
    --aligned "$RRNA/${sample}_rRNA" \
    --other "$NON_RRNA/${sample}_non_rRNA" \
    --workdir "$WORKDIR" \
    --threads "$THREADS" \
    > "$LOGS/${sample}.sortmerna.log" 2>&1

  echo "Finished $sample"
done
