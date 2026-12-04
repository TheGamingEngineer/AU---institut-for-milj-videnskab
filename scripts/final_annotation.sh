#!/bin/bash
set -euo pipefail

# -----------------------------
# Config-Paths
# -----------------------------
MERGED_VIRAL_CONTIGS="../../data_3/akba/pooled_true_results/merged_viral_contigs.fasta"
OUTPUT_DIR="../../data_3/akba/viral_analysis/pooled"
mkdir -p "$OUTPUT_DIR"

# Tools
PRODIGAL="$(which prodigal)"   # gene prediction
CDHIT="$(which cd-hit)"        # gene clustering

#  Taxonomic assignment with GeNomad
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate genomad
GENOMAD="$(which genomad)"
$GENOMAD annotate "$MERGED_VIRAL_CONTIGS" "$OUTPUT_DIR/genomad" "../../data_3/akba/tools_from_home/genomad_db/genomad_db" --cleanup
conda deactivate

# Gene clustering with CD-HIT (all samples together)
ALL_PROTEINS="$OUTPUT_DIR/all_proteins.faa"
mkdir -p "$OUTPUT_DIR/cdhit"

# gene prediction using prodigal
$PRODIGAL -i "$MERGED_VIRAL_CONTIGS" -a "$OUTPUT_DIR/all_proteins.faa" -d "$OUTPUT_DIR/all_genes.fna" -p meta

$CDHIT -i "$ALL_PROTEINS" -o "$OUTPUT_DIR/cdhit/clustered_proteins.faa" -c 0.9 -n 5 -d 0 -T 4 -M 16000

echo "Pipeline complete!"
