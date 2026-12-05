import pandas as pd
from Bio import SeqIO

def key(i):
    return i.split("|")[1] if "|" in i else i

cols = ["query", "target", "pident", "alnlen", "evalue", "bits", "qcov", "tcov"]
hits = pd.read_csv("module3_antithoeris/results/reps_vs_refs.tsv",
                   sep="\t", header=None, names=cols)
qlen = {key(r.id): len(r.seq) for r in SeqIO.parse(
        "module3_antithoeris/results/hp_50_rep_seq.fasta", "fasta")}
tlen = {key(r.id): len(r.seq) for r in SeqIO.parse(
        "module3_antithoeris/data/reviewed_refs.fasta", "fasta")}

summ = pd.read_csv("module3_antithoeris/results/hairpin_summary.csv")
ref_class = {r.accession: ("Tad1-like" if "Thoeris" in r.name else "Acb2-like")
             for r in summ[summ["reviewed"]].itertuples()}

best = hits.sort_values("bits", ascending=False).drop_duplicates("query").copy()
best["closest"] = best["target"].map(ref_class)
best["qlen"] = best["query"].map(qlen)
best["tlen"] = best["target"].map(tlen)
best["short_cov"] = (best["alnlen"] /
                     best[["qlen", "tlen"]].min(axis=1)).clip(upper=1)

acb = ((best["closest"] == "Acb2-like") & (best["short_cov"] >= 0.7)
       & (best["pident"] >= 30))
tad = ((best["closest"] == "Tad1-like") & (best["qcov"] >= 0.7)
       & (best["tcov"] >= 0.7) & (best["pident"] >= 30))
best["support"] = "partial match"
best.loc[acb | tad, "support"] = "full-length match"

cl = pd.read_csv("module3_antithoeris/results/hp50_clusters.csv")[
    ["rep", "size", "min_len", "max_len", "reviewed"]]
t = cl.merge(best[["query", "target", "closest", "pident", "evalue",
                   "qcov", "tcov", "short_cov", "support"]],
             left_on="rep", right_on="query", how="left")
t["closest"] = t["closest"].fillna("none")
t["support"] = t["support"].fillna("no hit")
t["holds_reviewed"] = t["reviewed"] > 0
t.drop(columns="query").to_csv(
    "module3_antithoeris/results/hp50_assigned_v3.csv", index=False)

print("Clusters:")
print(pd.crosstab(t["closest"], t["support"]))
print()
print("Proteins:")
print(t.pivot_table(index="closest", columns="support", values="size",
                    aggfunc="sum", fill_value=0))
print()
x = t[(t["support"] == "full-length match") & (~t["holds_reviewed"])]
print("Full-length matches in clusters WITHOUT a reviewed protein:",
      len(x), "clusters,", x["size"].sum(), "proteins")
print(x.sort_values("size", ascending=False)
        [["rep", "size", "min_len", "max_len", "target", "closest",
          "pident", "evalue"]].to_string(index=False))
