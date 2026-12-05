import pandas as pd

cl = pd.read_csv("results/final_groups.csv")

# Clusters whose representative was checked with InterPro (Steps 31 to 35)
interpro_va2 = {"ACQ42161.1", "WP_407906825.1", "BHC64887.1",
                "BHC64891.1", "AZM44177.1"}

cl.loc[cl["rep"].isin(interpro_va2), "group"] = "AcrVA2-like cluster"

def evidence(row):
    if row["rep"] in interpro_va2:
        return "InterPro: representative has AcrVA2-like family match"
    if row["group"] == "AcrVA2-like cluster":
        return "name only (not yet tested)"
    if row["group"] in ("AcrIF11 cluster", "Aca cluster"):
        return "name only (not yet tested)"
    return "untested"

cl["evidence"] = cl.apply(evidence, axis=1)
cl.to_csv("results/final_groups_v2.csv", index=False)

print(cl.groupby("group")["member"].count())
print()
print(cl.groupby(["group", "evidence"])["member"].count())
