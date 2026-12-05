import pandas as pd

# Clustering output: column 1 = representative, column 2 = member
cl = pd.read_csv("results/clusters/acr90_cluster.tsv", sep="\t",
                 header=None, names=["rep", "member"])

# Family labels and lengths from the earlier step
info = pd.read_csv("results/ecoli_acr_filtered_summary.csv")

df = cl.merge(info[["id", "family", "length"]],
              left_on="member", right_on="id")

summary = (df.groupby("rep")
             .agg(size=("member", "count"),
                  families=("family", lambda x: ", ".join(sorted(set(x)))),
                  min_len=("length", "min"),
                  max_len=("length", "max"))
             .sort_values("size", ascending=False)
             .reset_index())
summary.insert(0, "cluster", range(1, len(summary) + 1))

summary.to_csv("results/cluster_summary.csv", index=False)

print(summary.to_string(index=False))
print()
print("Clusters per family:")
print(df.groupby("family")["rep"].nunique())
