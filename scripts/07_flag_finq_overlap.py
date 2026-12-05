import pandas as pd

info = pd.read_csv("results/ecoli_acr_filtered_summary.csv")
best = pd.read_csv("results/va2_vs_finq_besthits.csv")

strong = set(best[(best["pident"] >= 90) & (best["qcov"] >= 0.8)]["query"])
weak = set(best["query"]) - strong

def flag(row):
    if row["family"] != "AcrVA2":
        return "not_applicable"
    if row["id"] in strong:
        return "identical_to_FinQ"
    if row["id"] in weak:
        return "weak_FinQ_match"
    return "no_FinQ_match"

info["finq_status"] = info.apply(flag, axis=1)
info.to_csv("results/ecoli_acr_flagged.csv", index=False)

print(info[info["family"] == "AcrVA2"]["finq_status"].value_counts())
