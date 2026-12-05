import pandas as pd

cols = ["query", "target", "pident", "alnlen", "evalue", "bits", "qcov", "tcov"]
hits = pd.read_csv("module3_antithoeris/results/reps_vs_refs.tsv",
                   sep="\t", header=None, names=cols)
summ = pd.read_csv("module3_antithoeris/results/hairpin_summary.csv")
ref_class = {r.accession: ("Tad1-like" if "Thoeris" in r.name else "Acb2-like")
             for r in summ[summ["reviewed"]].itertuples()}

best = hits.sort_values("bits", ascending=False).drop_duplicates("query").copy()
best["closest"] = best["target"].map(ref_class)
best["support"] = "partial match"
strong = (best["qcov"] >= 0.7) & (best["tcov"] >= 0.7) & (best["pident"] >= 30)
best.loc[strong, "support"] = "full-length match"

cl = pd.read_csv("module3_antithoeris/results/hp50_clusters.csv")[["rep", "size", "min_len", "max_len", "reviewed"]]
t = cl.merge(best[["query", "target", "closest", "pident", "qcov", "tcov", "evalue", "support"]],
             left_on="rep", right_on="query", how="left")
t["closest"] = t["closest"].fillna("none")
t["support"] = t["support"].fillna("no hit")
t["holds_reviewed"] = t["reviewed"] > 0
t.drop(columns="query").to_csv("module3_antithoeris/results/hp50_assigned_strict.csv", index=False)

print("Clusters:")
print(pd.crosstab(t["closest"], t["support"]))
print()
print("Proteins:")
print(t.pivot_table(index="closest", columns="support", values="size", aggfunc="sum", fill_value=0))
print()
print("Full-length matches in clusters WITHOUT a reviewed protein (the informative ones):")
x = t[(t["support"] == "full-length match") & (~t["holds_reviewed"])]
print(x.sort_values("size", ascending=False)
        [["rep", "size", "min_len", "max_len", "target", "closest", "pident", "qcov", "tcov"]]
        .head(15).to_string(index=False))
