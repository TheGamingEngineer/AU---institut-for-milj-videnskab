#!/bin/bash
set -euo pipefail


ASSEMBLY="../../data_3/akba/pooled_assembly_2"
OUT="../../data_3/akba/neordrp"
HMM="/data_2/Databases/NeoRdRp/NeoRdRp.2.1.hmm"

mkdir -p "$OUT"


if [[ ! -f $HMM ]]; then
 echo "ERROR: NeoRdRP HMM not found"
 exit 1
fi

shopt -s nullglob

for fasta in "$ASSEMBLY"/*_pooled.fasta; do
  sample=$(basename "$fasta" _pooled.fasta)

  prodigal -i "$fasta" -a "$OUT/${sample}.faa" -p meta -q

  hmmsearch --cpu 8 --tblout "$OUT/${sample}.tbl" "$HMM" "$OUT/${sample}.faa"  > "$OUT/${sample}.out"

  awk 'BEGIN { OFS="\t"; print "contig_id","protein_id","neordrp_model","evalue","bitscore" }
   !/^#/ {
       contig=$1 
       sub(/_[0-9]+$/,"", contig)
       print contig, $1, $3, $5, $6
   }
   ' "$OUT/${sample}.tbl" > "$OUT/${sample}_neordrp_hits.tsv"

done
