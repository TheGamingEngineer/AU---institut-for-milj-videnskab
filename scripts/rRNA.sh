#!/bin/bash
set -euo pipefail

SORTMERNA="/software/anaconda3/envs/mt_py3/bin/sortmerna"
BBDUK="/software/anaconda3/envs/mt_py3/bin/bbduk.sh"

DEDUP="../../data_3/akba/dedup"
RRNA="../../data_3/akba/rRNA"
NON_RRNA="../../data_3/akba/non_rRNA"
SORT_WORK="../../data_3/akba/sort_work"
LOGS="../../data_3/akba/logs"

THREADS=1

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

mkdir -p "$RRNA" "$NON_RRNA" "$SORT_WORK" "$LOGS"

for sample_dir in "$DEDUP"/*/; do
  sample=$(basename "$sample_dir")

  R1="$sample_dir/${sample}_R1.dedup.fastq.gz"
  R2="$sample_dir/${sample}_R2.dedup.fastq.gz"

  R1_clean="$sample_dir/${sample}_R1.cleaned.fastq.gz"
  R2_clean="$sample_dir/${sample}_R2.cleaned.fastq.gz"

  [[ -f "$R1" && -f "$R2" ]] || continue

  WORKDIR="$SORT_WORK/$sample"
  mkdir -p "$WORKDIR"

  echo "[$(date '+%Y-%m-%d %H:%M:%S')] Running bbduk on $sample"
	
  $BBDUK in1=$R1 in2=$R2 out1=$R1_clean out2=$R2_clean entropy=0.7 entropywindow=50 entropyk=5 threads=$THREADS > "$LOGS/${sample}.bbduk.log" 2>&1

  echo "[$(date '+%Y-%m-%d %H:%M:%S')] Running SortMeRNA on $sample"

  "$SORTMERNA" "${REF_ARGS[@]}" --reads "$R1_clean" --reads "$R2_clean" --paired_in --fastx --aligned "$RRNA/${sample}_rRNA" --other "$NON_RRNA/${sample}_non_rRNA" --workdir "$WORKDIR" --threads "$THREADS" > "$LOGS/${sample}.sortmerna.log" 2>&1

  rm -rf "$WORKDIR"

  echo "[$(date '+%Y-%m-%d %H:%M:%S')] Finishing $sample"

done

