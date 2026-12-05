import pandas as pd
from Bio import SeqIO

groups = pd.read_csv("results/final_groups_v4.csv")
ids = set(groups.loc[groups["group"] == "AcrIF11 cluster", "member"])

raw = SeqIO.parse("data/raw/ecoli_anticrispr.fasta", "fasta")
kept = [r for r in raw if r.id in ids and len(r.seq) >= 80]

SeqIO.write(kept, "data/processed/acrif11_like.fasta", "fasta")
print("Proteins in AcrIF11 group:", len(ids))
print("Kept (80 aa or longer):", len(kept))
