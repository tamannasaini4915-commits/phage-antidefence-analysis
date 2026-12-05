import pandas as pd

cols = ["query", "target", "pident", "alnlen", "evalue", "bits", "qcov", "tcov"]
hits = pd.read_csv("results/ref_vs_all.tsv", sep="\t", header=None, names=cols)

cl = pd.read_csv("results/clusters/all50_cluster.tsv", sep="\t",
                 header=None, names=["rep", "member"])
size = cl.groupby("rep").size().rename("cluster_size")
member_to_rep = dict(zip(cl["member"], cl["rep"]))

hits["cluster"] = hits["target"].map(member_to_rep)

tab = (hits.groupby("cluster")
           .agg(hits=("target", "count"),
                median_pident=("pident", "median"),
                max_pident=("pident", "max"),
                best_evalue=("evalue", "min"))
           .join(size)
           .sort_values("max_pident", ascending=False))
tab["fraction_hit"] = (tab["hits"] / tab["cluster_size"]).round(2)

print("Total hits:", len(hits))
print(tab.to_string())
