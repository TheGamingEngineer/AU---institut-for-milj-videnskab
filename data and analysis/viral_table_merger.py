import pandas as pd
from pathlib import Path
from Bio import SeqIO
import glob
import os



samples = ["CCZB1_CC13_S1",
           "CCZB1_CC14_S2",
           "CCZB1_CC15_S3",
           "CCZB1_CC16_S4",
           "CCZB1_CC17_S5",
           "CCZB1_CC18_S6",
           "CCZB1_CC19_S7",
           "CCZB1_CC20_S8",
           "CCZB1_CC21_S9",
           "CCZB1_CC22_S10",
           "CCZB1_CC23_S11",
           "CCZB1_CC24_S12",
           "CCZB1_CC25_S13",
           "CCZB1_CC26_S14",
           "CCZB1_CC27_S15",
           "CCZB1_CC28_S16",
           "CCZB1_CC29_S17",
           "CCZB1_CC30_S18",
           "CCZB1_CC31_S19",
           "CCZB1_CC32_S20",
           "CCZB1_CC33_S21"]

# make the folders for merged and pooled table files
OUTDIR = "pooled_results"
OUTDIR = Path(OUTDIR)
OUTDIR.mkdir(exist_ok=True)

MERGEDDIR = "merged_results"
MERGEDDIR = Path(MERGEDDIR)
MERGEDDIR.mkdir(exist_ok=True)

# record sample ID's for later
all_sample_ids = []

for id in samples:
    # reading the ID output files per sample
    VS = f"/data_3/akba/Viral_ID_VS_pure/{id}/final-viral-score.tsv"
    PS = f"/data_3/akba/Viral_ID_palmscan_pure/{id}/palmscan_{id}_output.tsv"
    NR = f"../../data_3/akba/neordrp/{id}_neordrp_hits.tsv"

    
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
    sample_id = id.split("_")[1]
    all_sample_ids.append(sample_id)
    df["sample_ID"] = sample_id
    
    # fill columns that might be missing
    for col in ["class", "hallmark", "max_score", "v check", "h check"]:
        if col not in df.columns:
            df[col] = 0

    
    # write merged table to merged_results folder
    df.to_csv(
        f"{MERGEDDIR}/merged_ID_{sample_id}.tsv",        # Output file name
        sep="\t",            # Tab separator
        index=False,         # Do not write row indices
        na_rep="",           # Represent NaN/None as empty string
    )

all_merged_dfs = []
# secondary loop for final pooling and viral separation.
for id in all_sample_ids:
    merged = pd.read_csv(f"{MERGEDDIR}/merged_ID_{id}.tsv", sep="\t")
    all_merged_dfs.append(merged)
    
final=pd.concat(all_merged_dfs, ignore_index=True)    

final.to_csv(f"{OUTDIR}/merged_viral_contigs.tsv",sep="\t",index=False,na_rep="")

# Path to the TSV file with contig IDs
tsv_file = f"{OUTDIR}/merged_viral_contigs.tsv"

# Read the contig IDs into a set
df = pd.read_csv(tsv_file, sep="\t")
contig_set = set(df["contig_id"])

print(f"Found {len(contig_set)} viral contig IDs to extract.")

# Path to pooled assemblies
assembly_dir = "/data_3/akba/pooled_assembly/"
assembly_pattern = os.path.join(assembly_dir, "*_pooled.fasta")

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


