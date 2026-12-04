#!/bin/bash
set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"


# ================================================
# CONFIGURATION
# ================================================
RAWDATA="../../data_3/akba/pooled_assembly_2/pooled/pooled.fasta"
OUTPUT_vir="../../data_3/akba/Viral_ID_VS_pooled"
OUTPUT_palm="../../data_3/akba/Viral_ID_palmscan_pooled"
OUT="../../data_3/akba/neordrp_pooled"
HMM="/data_2/Databases/NeoRdRp/NeoRdRp.2.1.hmm"

mkdir -p "$OUTPUT_vir"
mkdir -p "$OUTPUT_vir/.snakemake/metadata"
mkdir -p "$OUTPUT_palm"
mkdir -p "$OUT"

conda activate virsorter2_py39
# tool paths
VIRSORTER="$(which virsorter)"
SEQKIT="$(which seqkit)"

THREADS=4

# ----------------------------
# Clean FASTA for consistency
# ----------------------------
cleaned_fasta="$OUTPUT_vir/pooled_clean.fasta"
$SEQKIT seq -w 0 "$RAWDATA" | sed 's/ /_/g' > "$cleaned_fasta"

# ----------------------------
# Run VirSorter2
# ----------------------------
echo "Running VirSorter2..."
$VIRSORTER run all -i "$cleaned_fasta" -w "$OUTPUT_vir" --min-length 300 --include-groups "RNA" --db-dir "/data_3/akba/virsorter_db" --jobs 24 --latency-wait 1800 --conda-prefix "/data_3/akba/virsorter_db/conda_envs"

conda deactivate

PALMSCAN="/home/akba/tools/palmscan/bin/palmscan2"
SEQKIT="/usr/local/bin/seqkit"
TRANSEQ="$(which transeq)"

# **Convert nucleotide to amino acids** if needed (Palmscan only takes protein sequences!)
aa="$OUTPUT_palm/pooled_clean.aa.fasta"
$TRANSEQ -sequence "$cleaned_fasta" -outseq "$aa"  # from EMBOSS; or your favorite translation tool

# Run Palmscan
$PALMSCAN -search_pssms "$aa" \
              -tsv "$OUTPUT_palm/palmscan_pooled_output.tsv" \
              -threads $THREADS


conda activate viral_ID_NeoRdRp

shopt -s nullglob

prodigal -i "$RAWDATA" -a "$OUT/pooled.faa" -p meta -q

hmmsearch --cpu 8 --tblout "$OUT/pooled.tbl" "$HMM" "$OUT/pooled.faa"  > "$OUT/pooled.out"

awk 'BEGIN { OFS="\t"; print "contig_id","protein_id","neordrp_model","evalue","bitscore" }
   !/^#/ {
       contig=$1 
       sub(/_[0-9]+$/,"", contig)
       print contig, $1, $3, $5, $6
   }
   ' "$OUT/pooled.tbl" > "$OUT/pooled_neordrp_hits.tsv"

conda deactivate

python pooled_viral_table_merger.py

