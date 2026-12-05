import re
import pandas as pd
from Bio import SeqIO

recs = list(SeqIO.parse("module3_antithoeris/data/hairpin_uniprot.fasta", "fasta"))
rows = []
for r in recs:
    d = r.description
    rows.append({
        "accession": r.id.split("|")[1],
        "reviewed": r.id.startswith("sp|"),
        "name": re.search(r"\s(.+?) OS=", d).group(1),
        "organism": re.search(r"OS=(.+?) OX=", d).group(1),
        "length": len(r.seq),
    })
df = pd.DataFrame(rows)

def name_group(n):
    n = n.lower()
    if "thoeris anti-defense" in n or "tad1" in n:
        return "Tad1"
    if "anti-cbass" in n:
        return "Acb2"
    if "hairpin domain" in n:
        return "hairpin domain-containing (generic name)"
    return "other name"

df["name_group"] = df["name"].map(name_group)
df["source"] = df["organism"].map(
    lambda o: "phage" if "phage" in o.lower() else "non-phage organism")
df.to_csv("module3_antithoeris/results/hairpin_summary.csv", index=False)

print("Total:", len(df), " Reviewed:", df["reviewed"].sum())
print()
print(pd.crosstab(df["name_group"], df["source"]))
print()
print(df.groupby("name_group")["length"].describe()[["count", "min", "50%", "max"]])
print()
print("Most common names in the 'other name' group:")
print(df[df["name_group"] == "other name"]["name"].value_counts().head(15).to_string())
print()
print("Reviewed entries:")
print(df[df["reviewed"]][["accession", "name", "organism", "length"]].to_string(index=False))
