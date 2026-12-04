#!/bin/bash
set -euo pipefail
# ================================================
# CONFIGURATION
# ================================================
RAWDATA="../../data_3/akba/pooled_assembly_2"
OUTPUT="../../data_3/akba/Viral_ID_VS_pure"

mkdir -p "$OUTPUT"

# tool paths
VIRSORTER="$(which virsorter)"
SEQKIT="$(which seqkit)"

THREADS=4

# ================================================
# PROCESS EACH SAMPLE
# ================================================
for fasta in "$RAWDATA"/*_pooled.fasta; do
    sample=$(basename "$fasta" _pooled.fasta)
    sample_dir="$OUTPUT/$sample"
    mkdir -p "$sample_dir"
    
    if [ -f "$sample_dir/final-viral-score.tsv" ]; then
       echo "SKIPPING SAMPLE $sample, since it is already processed"
       continue
    fi

    echo "=== Processing sample: $sample ==="

    mkdir -p "$sample_dir/.snakemake/metadata"

    # ----------------------------
    # Clean FASTA for consistency
    # ----------------------------
    cleaned_fasta="$sample_dir/${sample}_clean.fasta"
    $SEQKIT seq -w 0 "$fasta" | sed 's/ /_/g' > "$cleaned_fasta"

    # ----------------------------
    # Run VirSorter2
    # ----------------------------
    echo "Running VirSorter2..."
    $VIRSORTER run all -i "$cleaned_fasta" -w "$sample_dir" --min-length 600 --include-groups "RNA" --db-dir "/data_3/akba/virsorter_db" --jobs 24 --latency-wait 1800 --conda-prefix "/data_3/akba/virsorter_db/conda_envs"
done

# ================================================
# MERGE VirSorter2 RESULTS
# ================================================
MERGED="$OUTPUT/merged_VirSorter2_viral.tsv"
MERGED_NON="$OUTPUT/merged_VirSorter2_non_viral.tsv"

echo -e "sample\tcontig_id\tcategory\tscore\tlength\tother_columns..." > "$MERGED"
echo -e "sample\tcontig_id\tcategory\tscore\tlength\tother_columns..." > "$MERGED_NON"

for f in "$OUTPUT"/*/virsorter-out/final-viral-combined.tsv; do
    [ -f "$f" ] || continue
    sample=$(basename "$(dirname "$f")")
    tail -n +2 "$f" | awk -v sample="$sample" 'BEGIN{OFS="\t"} $2<3 {print sample, $0}' >> "$MERGED"
    tail -n +2 "$f" | awk -v sample="$sample" 'BEGIN{OFS="\t"} $2>=3 {print sample, $0}' >> "$MERGED_NON"
done

