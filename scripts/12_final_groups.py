import re
import pandas as pd
from Bio import SeqIO

raw = list(SeqIO.parse("data/raw/ecoli_anticrispr.fasta", "fasta"))
desc = {r.id: r.description for r in raw}

def category(d):
    d = d.lower()
    if "acrva2" in d: return "AcrVA2"
    if "acrif11" in d: return "AcrIF11"
    if "aca2" in d or re.search(r"\baca\d", d): return "Aca"
    if "finq" in d or "fertility inhibition" in d: return "FinQ"
    if "hypothetical" in d or "uncharacterised" in d: return "hypothetical"
    return "other"

cl = pd.read_csv("results/clusters/all50_cluster.tsv", sep="\t",
                 header=None, names=["rep", "member"])
cl["category"] = cl["member"].map(lambda m: category(desc.get(m, "")))

def group(sub):
    cats = set(sub["category"])
    if "AcrVA2" in cats: return "AcrVA2-like cluster"
    if "AcrIF11" in cats: return "AcrIF11 cluster"
    if "Aca" in cats: return "Aca cluster"
    return "unrelated/other"

grp = cl.groupby("rep").apply(group).rename("group")
cl = cl.join(grp, on="rep")

print("Proteins and clusters per group:")
print(cl.groupby("group").agg(proteins=("member", "count"),
                              clusters=("rep", "nunique")))
print()

tab = (cl.groupby(["group", "rep"])
         .agg(size=("member", "count"),
              names=("category", lambda x: ", ".join(sorted(set(x)))))
         .reset_index().sort_values(["group", "size"], ascending=[True, False]))
print(tab.to_string(index=False))

cl.to_csv("results/final_groups.csv", index=False)
