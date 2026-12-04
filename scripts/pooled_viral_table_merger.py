import pandas as pd
from pathlib import Path
from Bio import SeqIO
import glob
import os


# make the folders for merged and pooled table files
OUTDIR = "../../data_3/akba/pooled_true_results"
OUTDIR = Path(OUTDIR)
OUTDIR.mkdir(exist_ok=True)

MERGEDDIR = "../../data_3/akba/merged_pooled_results"
MERGEDDIR = Path(MERGEDDIR)
MERGEDDIR.mkdir(exist_ok=True)

# reading the ID output files per sample
VS = f"/data_3/akba/Viral_ID_VS_pooled/final-viral-score.tsv"
PS = f"/data_3/akba/Viral_ID_palmscan_pooled/palmscan_pooled_output.tsv"
NR = f"../../data_3/akba/neordrp_pooled/pooled_neordrp_hits.tsv"

    
ps_df = pd.read_csv(PS, sep="\t")
vs_df = pd.read_csv(VS, sep="\t")
nr_df = pd.read_csv(NR, sep="\t")
    
# unifies contig ID across table type
ps_df["contig_id"] = ps_df["Label"].str.replace(r"_\d+$", "", regex=True)
vs_df["contig_id"] = vs_df["seqname"].str.replace(r"\|\|.*$", "", regex=True)
    
# merge tabels and label column for sample ID
df = (
        ps_df
        .merge(vs_df, on="contig_id", how="outer")
        .merge(nr_df, on="contig_id", how="outer")
        )

# fill columns that might be missing
for col in ["class", "hallmark", "max_score", "v check", "h check"]:
  if col not in df.columns:
    df[col] = 0

# save table
merged_table_path = f"{OUTDIR}/merged_viral_contigs.tsv"
df.to_csv(merged_table_path, sep="\t", index=False)

# Path to the TSV file with contig IDs
tsv_file = "../../data_3/akba/pooled_true_results/merged_viral_contigs.tsv"

# Read the contig IDs into a set
df = pd.read_csv(tsv_file, sep="\t")
contig_set = set(df["contig_id"])

print(f"Found {len(contig_set)} viral contig IDs to extract.")
    
# write merged table to merged_results folder
df.to_csv(
        f"{MERGEDDIR}/merged_ID_pooled.tsv",        # Output file name
        sep="\t",            # Tab separator
        index=False,         # Do not write row indices
        na_rep="",           # Represent NaN/None as empty string
    )

# Path to pooled assemblies
assembly_dir = "/data_3/akba/pooled_assembly_2/pooled/"
assembly_pattern = os.path.join(assembly_dir, "pooled.fasta")
    
# Output file
output_fasta = f"{OUTDIR}/merged_viral_contigs.fasta"
os.makedirs(os.path.dirname(output_fasta), exist_ok=True)

# Extract sequences and write to merged FASTA
count = 0

with open(output_fasta, "w") as out_handle:
    for fasta_file in glob.glob(assembly_pattern):
        sample = os.path.basename(fasta_file).replace("_pooled.fasta", "")

        for record in SeqIO.parse(fasta_file, "fasta"):
            if record.id in contig_set:
                record.id = f"{sample}|{record.id}"
                record.description = ""
                SeqIO.write(record, out_handle, "fasta")
                count += 1

print(f"Merged {count} sequences into {output_fasta}")
 ###########################################################

