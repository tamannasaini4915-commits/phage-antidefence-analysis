import re
import pandas as pd
from Bio import SeqIO

raw = list(SeqIO.parse("data/raw/ecoli_anticrispr.fasta", "fasta"))
desc = {r.id: r.description for r in raw}
length = {r.id: len(r.seq) for r in raw}

def category(d):
    d = d.lower()
    if "acrva2" in d: return "AcrVA2"
    if "acrif11" in d: return "AcrIF11"
    if "aca2" in d or re.search(r"\baca\d", d): return "Aca"
    if "finq" in d or "fertility inhibition" in d: return "FinQ"
    if "hypothetical" in d or "uncharacterised" in d or "uncharacterized" in d:
        return "hypothetical"
    return "other"

cl = pd.read_csv("results/clusters/all50_cluster.tsv", sep="\t",
                 header=None, names=["rep", "member"])
cl["category"] = cl["member"].map(lambda m: category(desc.get(m, "")))
cl["length"] = cl["member"].map(lambda m: length.get(m, 0))

counts = cl.groupby(["rep", "category"]).size().unstack(fill_value=0)
lens = cl.groupby("rep")["length"].agg(["min", "max"])
tab = counts.join(lens)
tab["total"] = counts.sum(axis=1)
tab = tab.sort_values("total", ascending=False)

tab.to_csv("results/all_clusters_by_name.csv")
print("Total clusters:", len(tab))
print()
print("Clusters that contain AcrVA2:")
print(tab[tab.get("AcrVA2", 0) > 0].to_string())
