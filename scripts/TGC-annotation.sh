#!/bin/bash
set -euo pipefail

# -----------------------------
# Config-Paths
# -----------------------------
MERGED_VIRAL_CONTIGS="pooled_results/merged_viral_contigs.fasta"  
READS_DIR="/data_3/akba/trimmed/"      
OUTPUT_DIR="viral_analysis"
mkdir -p "$OUTPUT_DIR"

# Tools
BBWRAP="$(which bbwrap.sh)"       # read mapping
PRODIGAL="$(which prodigal)"   # gene prediction
CDHIT="$(which cd-hit)"        # gene clustering

# -----------------------------
# Loop over trimmed samples
# -----------------------------
for fq1 in "$READS_DIR"/*_R1_001_trimmed.fastq.gz; do
    sample=$(basename "$fq1" _R1_001_trimmed.fastq.gz)
    fq2="${READS_DIR}/${sample}_R2_001_trimmed.fastq.gz"

    echo "Processing sample: $sample"

    SAMPLE_DIR="$OUTPUT_DIR/$sample"
    mkdir -p "$SAMPLE_DIR"

    #  Map reads to viral contigs with CoverM
    $BBWRAP ref=$MERGED_VIRAL_CONTIGS in1="$READS_DIR/${sample}_R1_001_trimmed.fastq.gz" in2="$READS_DIR/${sample}_R2_001_trimmed.fastq.gz" out="$OUTPUT_DIR/${sample}/mapped.bam"
done

#  Taxonomic assignment with GeNomad
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate genomad
GENOMAD="$(which genomad)"
$GENOMAD annotate "$MERGED_VIRAL_CONTIGS" "$OUTPUT_DIR/genomad" "genomad_db" --thread 16 --cleanup
conda deactivate

# Gene clustering with CD-HIT (all samples together)
ALL_PROTEINS="$OUTPUT_DIR/all_proteins.faa"
mkdir -p "$OUTPUT_DIR/cdhit"

# gene prediction using prodigal
$PRODIGAL -i "$MERGED_VIRAL_CONTIGS" -a "$OUTPUT_DIR/all_proteins.faa" -d "$OUTPUT_DIR/all_genes.fna" -p meta

$CDHIT -i "$ALL_PROTEINS" -o "$OUTPUT_DIR/cdhit/clustered_proteins.faa" -c 0.9 -n 5 -d 0 -T 4 -M 16000

echo "Pipeline complete!"


