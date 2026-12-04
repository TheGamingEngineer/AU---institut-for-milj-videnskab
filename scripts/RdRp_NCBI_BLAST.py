from Bio import SeqIO, Entrez, SearchIO
from Bio.Blast import NCBIWWW, NCBIXML
import pandas as pd
import numpy as np
import time
from io import StringIO

fasta="../../data_3/akba/RdRp_filtered_by_coverage.fasta"
data="../../data_3/akba/merged_viral_contigs.tsv"

df = pd.read_csv(data, sep='\t', header=0, dtype=str)


Entrez.email = "akba_1991@hotmail.com"
Entrez.api_key = "0128aaa0c0b8421ab3bd005f96b4e3a90b09"

results = []

for record in SeqIO.parse(fasta,"fasta"):
    ID = record.id
    if ID[-2:] in ("_1","_2","_3"):
        ID_cleaned = "_".join(ID.split("_")[:-1])
    else:
        ID_cleaned = ID
    sequence = str(record.seq)
    
    match_row = df[df["contig_id"] == ID_cleaned]
    group = match_row["Group"].values[0] if not match_row["Group"].isna().all() else np.nan
    group2 = match_row["Group2"].values[0] if not match_row["Group2"].isna().all() else np.nan
    
    print(f"ID:{ID}; Group:{group}; Group2:{group2}")

    try: 
        handle = NCBIWWW.qblast("blastp", "nr", sequence, hitlist_size=1)
        blast_xml = handle.read()
        handle.close()

        blast_results = NCBIXML.read(StringIO(blast_xml))

        if blast_results.alignments:
           print(f"initial BLAST for {ID_cleaned} succeeded")
           top_hit = blast_results.alignments[0]
           accession = top_hit.accession

           result_handle = Entrez.esummary(db="protein", id=accession)
           blast_record = Entrez.read(result_handle)
           result_handle.close()

           print(f"Acession-based search for {ID_cleaned} succeeded")
           taxid = blast_record[0]["TaxId"]

           tax_handle = Entrez.efetch(db="taxonomy", id=taxid, retmode="xml")
           tax_record = Entrez.read(tax_handle)
           tax_handle.close()
           print(f"Taxonomy search for {ID_cleaned} succeeded")

           phylum = np.nan

           for rank in tax_record[0]["LineageEx"]:
               if rank["Rank"] == "phylum":
                    phylum = rank["ScientificName"]
        
        else:
           print("Initial BLAST did not yield usable results")
           accession = None
           phylum = np.nan

        results.append({
            "contig_id":ID_cleaned,
            "Group":group,
            "Group2":group2,
            "ncbi_phylum":phylum,
            "ncbi_accession":accession})
        print(f"NCBI predicted phylum: {phylum}")

    except Exception as e:
        print(f"BLASTp failed for {ID_cleaned}: {e}")
        results.append({
            "contig_id":ID_cleaned,
            "Group":group,
            "Group2":group2,
            "ncbi_phylum":None,
            "ncbi_accession":None})

    time.sleep(1)
results_df = pd.DataFrame(results)
results_df.to_csv("blast_results_with_phylum.csv", index=False)

        
    
    
    

    
    
    
