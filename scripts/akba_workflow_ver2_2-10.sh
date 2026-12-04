#!/bin/bash
set -euo pipefail

mkdir -p logs

# trim reads
#echo "###### TRIMMING SAMPLES ######"
#conda run -n core ./trim_samples.sh 2>&1 | tee logs/trim.log

# first deduplication and rRNA identification
echo "###### DEDUPLICATION AND rRNA ######"
conda run -n rRNA-pipeline ./dedup_and_rRNA.sh 2>&1 | tee logs/dedup_rRNA.log

# rRNA removal
echo "###### rRNA REMOVAL ######"
conda run -n mt_py3 ./rRNA.sh 2>&1 | tee logs/rRNA.log

# assemble
echo "###### ASSEMBLY ######"
conda run -n viral_assembly ./reads_assemble.sh 2>&1 | tee logs/assembly.log

###########################################################################

# make contig table file
echo "###### MAKING CONTIG FILE ######"
RAWDATA="../../data_3/akba/pooled_assembly"
OUTPUT="../../data_3/akba/contig_data"

mkdir -p "$OUTPUT"

for fasta in $RAWDATA/*_pooled.fasta; do
    sample=$(basename "$fasta" _pooled.fasta)

    seqkit fx2tab -n -l -g -G "$fasta" | awk -v sample="$sample"  'BEGIN{OFS="\t"} {print sample, $0}' > "$OUTPUT/${sample}_contigs.tsv"
done

echo -e "sample\tcontig_id\tlength\tGC\tGC_skew" > $OUTPUT/all_contigs.tsv

for f in $OUTPUT/*_contigs.tsv; do
    tail -n +2 "$f" >> $OUTPUT/all_contigs.tsv
done
###########################################################################

# Viral ID with virsorter2 ]
echo "###### VIRAL ID - VIRSORTER ######"
conda run -n virsorter2_py39 ./viral_ID_virsorter.sh 2>&1 | tee logs/virsorter.log

# viral ID with HMMER + NeoRdRp
echo "###### VIRAL ID - HMMER + NeoRdRp ######"
conda run -n viral_ID_NeoRdRp ./viral_ID_neordrp.sh 2>&1 | tee logs/hmmer_neordrp.log

# viral ID with palmscan
echo "###### VIRAL ID - PALMSCAN ######"
./viral_ID_palmscan.sh 2>&1 | tee logs/PS.log

# merge viral ID tables
echo "###### MERGE VIRAL TABLES ######"
python viral_table_merger.py 2>&1 | tee logs/VTM.log

# last annotation steps
echo "###### LAST ANNOTATION STEPS ######"
conda run -n annotation ./TGC-annotation.sh 2>&1 | tee logs/annotation.log
