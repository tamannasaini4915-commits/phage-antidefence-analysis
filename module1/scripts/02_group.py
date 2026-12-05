import re
import pandas as pd
from Bio import SeqIO

def key(i):
    return i.split("|")[1] if "|" in i else i

raw = list(SeqIO.parse("data/raw/ecoli_anticrispr.fasta", "fasta"))
desc = {key(r.id): r.description for r in raw}
length = {key(r.id): len(r.seq) for r in raw}

def category(d):
    d = d.lower()
    if "acrva2" in d: return "AcrVA2"
    if "acrif11" in d: return "AcrIF11"
    if "aca2" in d or re.search(r"\baca\d", d): return "Aca"
    return "other"

# Manual InterPro checks (web, search by sequence, 5 December 2026) on
# cluster representatives. IPR058915 = AcrVA2-like, IPR058829 = AcrIF11-like.
INTERPRO = {
    "ACQ42161.1": "AcrVA2-like", "WP_407906825.1": "AcrVA2-like",
    "BHC64887.1": "AcrVA2-like", "BHC64891.1": "AcrVA2-like",
    "AZM44177.1": "AcrVA2-like", "KOA25645.1": "AcrIF11-like",
    "WP_329817096.1": "none predicted",
}

cl = pd.read_csv("module1/results/clusters/all50_cluster.tsv", sep="\t",
                 header=None, names=["rep", "accession"])
cl["category"] = cl["accession"].map(lambda a: category(desc.get(a, "")))
cl["length"] = cl["accession"].map(length)

rows = {}
for rep, sub in cl.groupby("rep"):
    cats = set(sub["category"])
    if rep in INTERPRO:
        fam = INTERPRO[rep]
        group = fam if fam != "none predicted" else "unclassified"
        rows[rep] = (group, "InterPro: " + fam)
    else:
        group = ("AcrVA2-like" if "AcrVA2" in cats else
                 "AcrIF11-like" if "AcrIF11" in cats else
                 "Aca" if "Aca" in cats else "unclassified")
        rows[rep] = (group, "name only" if group != "unclassified" else "untested")
cl["group"] = cl["rep"].map(lambda r: rows[r][0])
cl["evidence"] = cl["rep"].map(lambda r: rows[r][1])
cl.to_csv("module1/results/final_groups.csv", index=False)

print("Proteins:", len(cl), " Clusters:", cl["rep"].nunique())
print("IDs not found in raw file:", int(cl["accession"].map(lambda a: a not in desc).sum()))
print("InterPro representatives missing from clusters:", set(INTERPRO) - set(cl["rep"]))
print()
print(cl.groupby(["group", "evidence"]).size().to_string())
