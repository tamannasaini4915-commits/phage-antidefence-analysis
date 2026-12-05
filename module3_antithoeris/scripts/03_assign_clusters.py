import pandas as pd

cols = ["query", "target", "pident", "alnlen", "evalue", "bits", "qcov", "tcov"]
try:
    hits = pd.read_csv("module3_antithoeris/results/reps_vs_refs.tsv",
                       sep="\t", header=None, names=cols)
except pd.errors.EmptyDataError:
    hits = pd.DataFrame(columns=cols)

summ = pd.read_csv("module3_antithoeris/results/hairpin_summary.csv")
ref_class = {r.accession: ("Tad1-like" if "Thoeris" in r.name else "Acb2-like")
             for r in summ[summ["reviewed"]].itertuples()}

best = hits.sort_values("bits", ascending=False).drop_duplicates("query").copy()
best["class"] = best["target"].map(ref_class)

cl = pd.read_csv("module3_antithoeris/results/hp50_clusters.csv")[["rep", "size", "min_len", "max_len"]]
t = cl.merge(best[["query", "target", "class", "pident", "qcov"]],
             left_on="rep", right_on="query", how="left")
t["class"] = t["class"].fillna("no hit")
t.drop(columns="query").to_csv("module3_antithoeris/results/hp50_assigned.csv", index=False)

print("Clusters and proteins by closest reviewed protein:")
print(t.groupby("class").agg(clusters=("rep", "count"), proteins=("size", "sum")))
print()
print("Ten largest clusters:")
print(t.sort_values("size", ascending=False).head(10)
        [["rep", "size", "min_len", "max_len", "target", "class", "pident", "qcov"]]
        .to_string(index=False))
print()
print("Median identity of best hit, by class:")
print(t.groupby("class")["pident"].median())
