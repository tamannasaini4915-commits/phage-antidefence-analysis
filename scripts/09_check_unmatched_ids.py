from Bio import SeqIO
import pandas as pd

raw = {r.id for r in SeqIO.parse("data/raw/ecoli_anticrispr.fasta", "fasta")}
cl = pd.read_csv("results/clusters/all50_cluster.tsv", sep="\t",
                 header=None, names=["rep", "member"])

missing = cl[~cl["member"].isin(raw)]
print("Members in clustering:", len(cl))
print("Not matched to raw file IDs:", len(missing))
print(missing.to_string(index=False))
