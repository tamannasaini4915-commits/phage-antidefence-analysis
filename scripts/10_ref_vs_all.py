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

cols = ["query", "target", "pident", "alnlen", "evalue", "bits", "qcov", "tcov"]
try:
    df = pd.read_csv("results/ref_vs_all.tsv", sep="\t", header=None, names=cols)
except pd.errors.EmptyDataError:
    print("No hits found at e-value 1e-3.")
    raise SystemExit

df["category"] = df["target"].map(lambda t: category(desc.get(t, "")))
print("Total hits:", len(df))
print()
print(df.groupby("category").agg(hits=("target", "count"),
                                 best_pident=("pident", "max"),
                                 best_evalue=("evalue", "min"),
                                 best_qcov=("qcov", "max")))
print()
print("Top 10 hits:")
print(df.sort_values("bits", ascending=False).head(10)
        [["target", "category", "pident", "alnlen", "evalue", "qcov"]]
        .to_string(index=False))
