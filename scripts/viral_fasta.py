import pandas as pd
from Bio import SeqIO
from pathlib import Path
import glob
import os

print("gathering names from names.txt.")
headers = set(line.strip() for line in open("names.txt", 'r', encoding='utf-8') if line.strip())

content={}
count=0

print("handling the pooled assembly results")
assembly_pattern = os.path.join("/data_3/akba/pooled_assembly_2/", "*_pooled.fasta")
for filename in glob.glob(assembly_pattern):
	print(f"parsing {filename}")
	for record in SeqIO.parse(filename,"fasta"):
		if record.id in headers and record.id not in content.keys():
			content[record.id]=record.seq
			count+=1

print("Gathering nucleotides into fasta file")
with open("merged_viral_contigs.fasta", "w") as out_f:
    for seq_id, seq in content.items():
        out_f.write(f">{seq_id}\n{seq}\n")

print("\n========== SUMMARY ==========")
print(f"IDs in names.txt: {len(headers)}")
print(f"Sequences found: {count}")
print(f"Missing: {len(headers) - count}")
print("job's done.")
