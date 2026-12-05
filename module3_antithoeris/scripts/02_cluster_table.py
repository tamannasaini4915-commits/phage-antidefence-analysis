import pandas as pd

df = pd.read_csv("module3_antithoeris/results/hairpin_summary.csv")
cl = pd.read_csv("module3_antithoeris/results/hp_50_cluster.tsv", sep="\t",
                 header=None, names=["rep", "accession"])
m = cl.merge(df, on="accession", how="left")
print("Members not matched to the table:", m["name"].isna().sum())

def groups(x):
    return ", ".join(f"{k}:{v}" for k, v in x.value_counts().items())

tab = (m.groupby("rep")
        .agg(size=("accession", "count"),
             min_len=("length", "min"),
             max_len=("length", "max"),
             reviewed=("reviewed", "sum"),
             names=("name_group", groups))
        .sort_values("size", ascending=False)
        .reset_index())
tab.to_csv("module3_antithoeris/results/hp50_clusters.csv", index=False)

sizes = tab["size"]
print("Clusters:", len(tab), " singletons:", (sizes == 1).sum(),
      " clusters of 10 or more:", (sizes >= 10).sum())
print()
print("Ten largest clusters:")
print(tab.head(10).to_string(index=False))
print()
print("Clusters containing a reviewed (named Acb2 or Tad1) protein:")
rev = m[m["reviewed"]][["accession", "name_group", "rep"]]
print(rev.to_string(index=False))
