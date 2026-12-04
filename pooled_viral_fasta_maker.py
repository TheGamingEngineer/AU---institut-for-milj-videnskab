import pandas as pd
from Bio import SeqIO
from pathlib import Path

# Paths
MERGED_TABLE = "/home/akba/pooled_true_results/merged_viral_contigs.tsv"
CONTIGS_DIR = Path("/data_3/akba/pooled_assembly_2/pooled")
OUTPUT_FASTA = "/home/akba/pooled_true_results/merged_viral_contigs.fasta"

# Load merged viral table
merged_df = pd.read_csv(MERGED_TABLE, sep="\t")

# Get all unique contig IDs
viral_contigs = set(merged_df["contig_id"])

# Write output FASTA
with open(OUTPUT_FASTA, "w") as out_f:
    for fasta_file in CONTIGS_DIR.glob("*.fasta"):
        for record in SeqIO.parse(fasta_file, "fasta"):
            if record.id in viral_contigs:
                SeqIO.write(record, out_f, "fasta")

print(f"Done! {OUTPUT_FASTA} created with {len(viral_contigs)} viral contigs.")
