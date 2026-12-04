#!/usr/bin/env python3
import pandas as pd
from Bio import SeqIO
import glob
import os

# Path to the TSV file with contig IDs
tsv_file = "/home/akba/pooled_results/merged_viral_contigs.tsv"

# Read the contig IDs into a set
df = pd.read_csv(tsv_file, sep="\t")
contig_set = set(df["contig_id"])

print(f"Found {len(contig_set)} viral contig IDs to extract.")

# Path to pooled assemblies
assembly_dir = "/data_3/akba/pooled_assembly/"
assembly_pattern = os.path.join(assembly_dir, "*_pooled.fasta")

# Output file
output_fasta = "/home/akba/pooled_results/merged_viral_contigs.fasta"
os.makedirs(os.path.dirname(output_fasta), exist_ok=True)

# Extract sequences and write to merged FASTA
count = 0
with open(output_fasta, "w") as out_handle:
    for fasta_file in glob.glob(assembly_pattern):
        for record in SeqIO.parse(fasta_file, "fasta"):
            if record.id in contig_set:
                SeqIO.write(record, out_handle, "fasta")
                count += 1

print(f"Merged {count} sequences into {output_fasta}")
