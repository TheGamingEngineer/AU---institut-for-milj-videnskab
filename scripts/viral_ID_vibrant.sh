#!/bin/bash
set -euo pipefail
# ================================================
# CONFIGURATION
# ================================================
RAWDATA="../../data_3/akba/pooled_assembly"
OUTPUT="/home/akba/Viral_ID"

mkdir -p "$OUTPUT"

# tool paths
VIBRANT=$(which VIBRANT_run.py)
SEQKIT=$(which seqkit)
V_DB="$HOME/VIBRANT_local/databases"


THREADS=4

# ================================================
# PROCESS EACH SAMPLE
# ================================================
for fasta in "$RAWDATA"/*_pooled.fasta; do
    sample=$(basename "$fasta" _pooled.fasta)
    sample_dir="$OUTPUT/$sample"
    mkdir -p "$sample_dir"

    echo "=== Processing sample: $sample ==="

    # ----------------------------
    # Clean FASTA for consistency
    # ----------------------------
    cleaned_fasta="$sample_dir/${sample}_clean.fasta"
    $SEQKIT seq -w 0 "$fasta" | sed 's/ /_/g' > "$cleaned_fasta"

    # ----------------------------
    # Run VIBRANT
    # ----------------------------
    echo "Running VIBRANT..."
    vibrant_out="$sample_dir/vibrant_out"
    export VIBRANT_DB="$HOME/VIBRANT_db/setup"
    mkdir -p "$vibrant_out"
    $VIBRANT -i "$cleaned_fasta" -t $THREADS -folder "$vibrant_out" -k "$V_DB/KEGG_profiles_prokaryotes.HMM" -p "$V_DB/Pfam-A_v32.HMM" -v "$V_DB/VOGDB94_phage.HMM" -e "$V_DB/Pfam-A_plasmid_v32.HMM" -a "$V_DB/Pfam-A_phage_v32.HMM"
done

# ================================================
# OPTIONAL: Merge VIBRANT RESULTS
# ================================================
MERGED_VIBRANT="$OUTPUT/merged_VIBRANT_viral.tsv"
MERGED_VIBRANT_NON="$OUTPUT/merged_VIBRANT_non_viral.tsv"

echo -e "sample\tcontig_id\tVIBRANT_category\tother_columns..." > "$MERGED_VIBRANT"
echo -e "sample\tcontig_id\tVIBRANT_category\tother_columns..." > "$MERGED_VIBRANT_NON"

for d in "$OUTPUT"/*/vibrant_out; do
    [ -d "$d" ] || continue
    sample=$(basename "$(dirname "$d")")
    vibrant_table="$d/VIBRANT_summary_table.tsv"
    [ -f "$vibrant_table" ] || continue

    tail -n +2 "$vibrant_table" | awk -v sample="$sample" 'BEGIN{OFS="\t"} $3=="Virus" {print sample, $0}' >> "$MERGED_VIBRANT"
    tail -n +2 "$vibrant_table" | awk -v sample="$sample" 'BEGIN{OFS="\t"} $3!="Virus" {print sample, $0}' >> "$MERGED_VIBRANT_NON"
done
