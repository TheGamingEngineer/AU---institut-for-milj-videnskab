#!/bin/bash
set -euo pipefail

mkdir -p logs

# trim reads
echo "###### TRIMMING SAMPLES ######"
#conda activate core
#./trim_samples.sh 
#conda deactivate

# first deduplication and rRNA identification
echo "###### DEDUPLICATION AND rRNA ######"
conda activate rRNA-pipeline 
./dedup_and_rRNA.sh
conda deactivate

# assemble
echo "###### ASSEMBLY ######"
conda activate viral_assembly
./reads_assemble.sh
conda deactivate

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
conda activate virsorter2_py39
./viral_ID_virsorter.sh
conda deactivate

# viral ID with HMMER + NeoRdRp
echo "###### VIRAL ID - HMMER + NeoRdRp ######"
conda activate viral_ID_NeoRdRp
./viral_ID_neordrp.sh
conda deactivate

# viral ID with palmscan
echo "###### VIRAL ID - PALMSCAN ######"
./viral_ID_palmscan.sh > logs/PS.log 2>&1

# merge viral ID tables
echo "###### MERGE VIRAL TABLES ######"
python viral_table_merger.py > logs/VTM.log 2>&1

# last annotation steps
echo "###### LAST ANNOTATION STEPS ######"
conda activate annotation
./TGC-annotation.sh
conda deactivate
