#!/bin/bash
set -euo pipefail

RAWDATA="../../data_3/akba/pooled_assembly_2"
OUTPUT="../../data_3/akba/Viral_ID_palmscan_pure"

mkdir -p "$OUTPUT"

# functions
PALMSCAN="/home/akba/tools/palmscan/bin/palmscan2"
SEQKIT="/usr/local/bin/seqkit"
TRANSEQ="$(which transeq)"

if [ ! -x "$PALMSCAN" ]; then
    echo "ERROR: PalmScan not executable at $PALMSCAN"
    exit 1
fi

THREADS=4

for fasta in "$RAWDATA"/*_pooled.fasta; do
    sample=$(basename "$fasta" _pooled.fasta)
    
    mkdir -p "$OUTPUT/$sample"

    # Clean FASTA: line breaks + header spaces
    $SEQKIT seq -w 0 "$fasta" | sed 's/ /_/g' > "$OUTPUT/$sample/${sample}_clean.fasta"

    # **Convert nucleotide to amino acids** if needed (Palmscan only takes protein sequences!)
    aa="$OUTPUT/$sample/${sample}_clean.aa.fasta"
    cleaned="$OUTPUT/$sample/${sample}_clean.fasta"
    $TRANSEQ -sequence "$cleaned" -outseq "$aa"  # from EMBOSS; or your favorite translation tool

    # Run Palmscan
    $PALMSCAN -search_pssms "$aa" \
              -tsv "$OUTPUT/$sample/palmscan_${sample}_output.tsv" \
              -threads $THREADS

done
