import pandas as pd

cl = pd.read_csv("results/final_groups_v3.csv")

mask = cl["rep"] == "KOA25645.1"
cl.loc[mask, "evidence"] = "InterPro: representative has AcrIF11-like family match"

cl.to_csv("results/final_groups_v4.csv", index=False)
print(cl.groupby(["group", "evidence"])["member"].count())
