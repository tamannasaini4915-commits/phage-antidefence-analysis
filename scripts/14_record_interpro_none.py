import pandas as pd

cl = pd.read_csv("results/final_groups_v2.csv")

mask = cl["rep"] == "WP_329817096.1"
cl.loc[mask, "evidence"] = "InterPro: representative has no family match (None predicted)"

cl.to_csv("results/final_groups_v3.csv", index=False)

print(cl.groupby(["group", "evidence"])["member"].count())
