### TRIM READS ####

#!/bin/bash
set -euo pipefail
shopt -s nullglob


# Base folders
RAWDATA="../../data_3/akba/Villum_2022_Feb_rawdata"
ADAPTERS="../../data_3/akba/adapters"
OUTPUT="../../data_3/akba/trimmed"

mkdir -p "$OUTPUT"

# Loop over each subfolder (CC[n])
for sample_dir in "$RAWDATA"/CC*; do
    for R1 in "$sample_dir"/*_R1_001.fastq.gz; do
    	sample_name=$(basename "$R1" _R1_001.fastq.gz)
    	echo "Processing sample: $sample_name"

    	R2="${R1/_R1_/_R2_}"
	
    	out_R1="$OUTPUT/${sample_name}_R1_001_trimmed.fastq.gz"
    	out_R2="$OUTPUT/${sample_name}_R2_001_trimmed.fastq.gz"

        adapter_R1="$ADAPTERS/${sample_name}_R1_001.fastq.gz.fasta"
        adapter_R2="$ADAPTERS/${sample_name}_R2_001.fastq.gz.fasta"

   	if [[ -s "$adapter_R1" && -s "$adapter_R2" ]]; then
        	cutadapt -q 20 --minimum-length 50 --pair-filter=both -a file:"$adapter_R1" -A file:"$adapter_R2" -o "$out_R1" -p "$out_R2" "$R1" "$R2"
	elif [[ -s "$adapter_R1" ]]; then
		cutadapt -q 20 --minimum-length 50 --pair-filter=both -a file:"$adapter_R1" -o "$out_R1" -p "$out_R2" "$R1" "$R2"
	elif [[ -s "$adapter_R2" ]]; then
		cutadapt -q 20 --minimum-length 50 --pair-filter=both -A file:"$adapter_R2" -o "$out_R1" -p "$out_R2" "$R1" "$R2"
	else
        	cutadapt -q 20 --minimum-length 50 --pair-filter=both -o "$out_R1" -p "$out_R2" "$R1" "$R2"
    	fi
    done
done


################################################################################################################

### READ DEDUPLICATION, POOLING, REPAIRING, AND ASSEMBLY ###

conda activate rna_pipeline
#!/bin/bash
set -euo pipefail
set -x


# functions
CLUMPIFY=$(which clumpify.sh)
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
echo "using clumpify.sh at: $CLUMPIFY"


# Base folders
RAWDATA="../../data_3/akba/trimmed"
MEGA_OUTPUT="../../data_3/akba/megahit_2"
SPADES_OUTPUT="../../data_3/akba/spades_2"
POOLED_OUTPUT="../../data_3/akba/pooled_assembly_2"
REPAIRED="../../data_3/akba/pre_assembly_repairs_2"
DEDUP="../../data_3/akba/dedup_2"

# make the output
mkdir -p "$MEGA_OUTPUT"
mkdir -p "$SPADES_OUTPUT"
mkdir -p "$POOLED_OUTPUT"
mkdir -p "$REPAIRED"
mkdir -p "$DEDUP"

########################################### assembly for pooled samples  ##########################################################################
mkdir -p "$DEDUP/pooled/"
mkdir -p "$POOLED_OUTPUT/pooled"
mkdir -p "$SPADES_OUTPUT/pooled"

POOLED_R1="$POOLED_OUTPUT/pooled/pooled_all_samples_R1.fastq.gz"
POOLED_R2="$POOLED_OUTPUT/pooled/pooled_all_samples_R2.fastq.gz"

for sample_dir in "$DEDUP"/*; do
	[[ $(basename "$sample_dir") == "pooled" ]] && continue

	sample_name=$(basename "$sample_dir")
	R1="$sample_dir/${sample_name}_R1.dedup.fastq.gz"
	R2="$sample_dir/${sample_name}_R2.dedup.fastq.gz"

	cat "$R1" >> "$POOLED_R1"
	cat "$R2" >> "$POOLED_R2"
done

REPAIR_POOL_R1="$DEDUP/pooled/pooled_all_samples_R1_repaired.fastq.gz"
REPAIR_POOL_R2="$DEDUP/pooled/pooled_all_samples_R2_repaired.fastq.gz"
DEDUP_POOL_R1="$DEDUP/pooled/pooled_all_samples_R1_dedup.fastq.gz"
DEDUP_POOL_R2="$DEDUP/pooled/pooled_all_samples_R2_dedup.fastq.gz"

$REPAIR in1="$POOLED_R1" in2="$POOLED_R2" out1="$REPAIR_POOL_R1" out2="$REPAIR_POOL_R2" outs="$DEDUP/pooled/pooled_all_samples_unpaired.fastq.gz"
$CLUMPIFY in1="$REPAIR_POOL_R1" in2="$REPAIR_POOL_R2" out1="$DEDUP_POOL_R1" out2="$DEDUP_POOL_R2" dedupe subs=0

# assembly
$MEGAHIT -1 "$DEDUP_POOL_R1" -2 "$DEDUP_POOL_R2" -o "$MEGA_OUTPUT/pooled" --min-contig-len 300 -t 16
$SPADES -1 "$DEDUP_POOL_R1" -2 "$DEDUP_POOL_R2" -o "$SPADES_OUTPUT/pooled" -t 16

POOLED_TEMP="$POOLED_OUTPUT/pooled/pooled_temp.fasta"
POOLED_RAW="$POOLED_OUTPUT/pooled/pooled_raw.fasta"
POOLED_FINAL="$POOLED_OUTPUT/pooled/pooled.fasta"

# pooling assembly files
cat "$MEGA_OUTPUT/pooled/final.contigs.fa" "$SPADES_OUTPUT/pooled/transcripts.fasta" > "$POOLED_TEMP"

# post-assembly deduplication
$DEDUPE in="$POOLED_TEMP" out="$POOLED_RAW"
rm "$POOLED_TEMP"

# clean <300bp contigs out
$SEQKIT seq -m 300 "$POOLED_RAW" > "$POOLED_FINAL"
rm "$POOLED_RAW"

conda deactivate

################################################################################################################

### VIRAL IDENTIFICATION ###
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

PALMSCAN="../../data_3/akba/tools_from_home/palmscan/bin/palmscan2"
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


################################################################################################################

### READ MAPPING ###
#!/bin/bash
set -euo pipefail

MERGED_VIRAL_CONTIGS="../../data_3/akba/pooled_true_results/merged_viral_contigs.fasta"
READS_DIR="../../data_3/akba/trimmed"
OUTPUT_DIR="../../data_3/akba/viral_analysis/pooled"
THREADS=8

mkdir -p "$OUTPUT_DIR"

conda activate bbmap_wrap

BBWRAP="$(which bbwrap.sh)"

if [ -z "$BBWRAP" ]; then
    echo "ERROR: bbwrap.sh not found in PATH"
    exit 1
fi

echo "Using BBWrap at: $BBWRAP"
echo "Threads: $THREADS"
echo

# ------------------------------------------------------
# Step 1: Map reads and compute per-sample coverage
# ------------------------------------------------------


for fq1 in $READS_DIR/*_R1_001_trimmed.fastq.gz; do
	sample=$(basename "$fq1" "_R1_001_trimmed.fastq.gz")
	fq2="${READS_DIR}/${sample}_R2_001_trimmed.fastq.gz"
	echo "Processing sample: $sample"
	echo "fq1 = $fq1"
	echo "fq2 = $fq2"

	SAMPLE_DIR="$OUTPUT_DIR/$sample"
	mkdir -p "$SAMPLE_DIR"
	
	out="$SAMPLE_DIR/mapped.sam"
	
	out_bam="$SAMPLE_DIR/mapped.sorted.bam"

	# Mapping
	$BBWRAP ref="$MERGED_VIRAL_CONTIGS" \
        	in1="$fq1" \
        	in2="$fq2" \
        	out="$out" \
        	threads=$THREADS

	# Convert and sort
	samtools view -bS "$out" \
        	| samtools sort -@ $THREADS -o "$out_bam"

	samtools index "$out_bam"
	rm "$out"

	# compute coverage per contig
	samtools coverage "$out_bam" \
        	| tail -n +2 \
        	| awk '{print $1"\t"$6"\t"$7}' \
        	> "$SAMPLE_DIR/${sample}.coverage.txt"

	echo "Finished mapping"
done
conda deactivate

################################################################################################################

### GENE ANNOTATION AND TAXONOMIC ASSIGNMENT ###
conda activate viral_tools
-#!/bin/bash
set -euo pipefail

# -----------------------------
# Config-Paths
# -----------------------------
MERGED_VIRAL_CONTIGS="pooled_true_results/merged_viral_contigs.fasta"
READS_DIR="/data_3/akba/trimmed/"
OUTPUT_DIR="viral_analysis/pooled"
mkdir -p "$OUTPUT_DIR"

# Tools
PRODIGAL="$(which prodigal)"   # gene prediction
CDHIT="$(which cd-hit)"        # gene clustering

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

conda deactivate

################################################################################################################

### EXTRACTION OF MAPPED COUNT, COVERAGE, AND DEPTH BASED ON COVERAGE>=50 THRESHOLD ###
conda activate bbmap_wrap
#!/bin/bash
set -euo pipefail

MERGED_VIRAL_CONTIGS="../../pooled_true_results/merged_viral_contigs.fasta"
READS_DIR="../../data_3/akba/trimmed"
OUTPUT_DIR="../../data_3/akba/viral_analysis/pooled"
THREADS=8

mkdir -p "$OUTPUT_DIR"

BBWRAP="$(which bbwrap.sh)"

if [ -z "$BBWRAP" ]; then
    echo "ERROR: bbwrap.sh not found in PATH"
    exit 1
fi

echo "Using BBWrap at: $BBWRAP"
echo "Threads: $THREADS"
echo

echo "Building combined mean depth matrix..."

cd "$OUTPUT_DIR"

# Master contig list
grep "^>" "$MERGED_VIRAL_CONTIGS" | sed 's/>//' | sort > all_contigs.txt

for matrix in viral_meandepth_matrix.tsv viral_coverage_matrix.tsv viral_readcount_matrix.tsv; do
    echo -ne "contig" > "$matrix"
    for sample_dir in */; do
        sample=${sample_dir%/}
        echo -ne "\t$sample" >> "$matrix"
    done
    echo >> "$matrix"
done

# Fill matrix
while read contig; do
    echo -ne "$contig" >> viral_meandepth_matrix.tsv
    echo -ne "$contig" >> viral_coverage_matrix.tsv
    echo -ne "$contig" >> viral_readcount_matrix.tsv

    for sample_dir in */; do
        sample=${sample_dir%/}
        cov_file="$sample/${sample}.coverage.txt"

        if [ ! -f "$cov_file" ]; then
            value=0
        else
            # Only keep values if breadth >=50%
            value=$(awk -v c="$contig" '$1==c && $2>=50 {print $3}' "$cov_file" || true)
        fi
        echo -ne "\t${value:-0}" >> viral_meandepth_matrix.tsv

        if [ ! -f "$cov_file" ]; then
            value=0
        else
            value=$(awk -v c="$contig" '$1==c && $2>=50 {print $2}' "$cov_file" || true)
        fi
        echo -ne "\t${value:-0}" >> viral_coverage_matrix.tsv

        if [ ! -f "$cov_file" ]; then
            value=0
        else
            value=$(awk -v c="$contig" '$1==c && $2>=50 {print $4}' "$cov_file" || true)
        fi
        echo -ne "\t${value:-0}" >> viral_readcount_matrix.tsv
    done

    echo >> viral_meandepth_matrix.tsv
    echo >> viral_coverage_matrix.tsv
    echo >> viral_readcount_matrix.tsv
done < all_contigs.txt

echo "Pipeline complete."
echo "Matrices created:"
echo "$OUTPUT_DIR/viral_meandepth_matrix.tsv"
echo "$OUTPUT_DIR/viral_coverage_matrix.tsv"
echo "$OUTPUT_DIR/viral_readcount_matrix.tsv"

conda deactivate

################################################################################################################