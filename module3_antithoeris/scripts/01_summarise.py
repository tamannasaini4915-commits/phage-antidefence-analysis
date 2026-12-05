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
    if "thoeris anti-defense" in n:
        return "Tad1 (named)"
    if "anti-cbass" in n:
        return "Acb2 (named)"
    if "hairpin domain-containing" in n:
        return "generic hairpin name"
    if "vs.4" in n or "duf7681" in n:
        return "vs.4 / DUF7681 name"
    return "other name"

df["name_group"] = df["name"].map(name_group)
df["source"] = df["organism"].map(
    lambda o: "phage" if "phage" in o.lower() else "non-phage label")
df["length_bin"] = pd.cut(df["length"], [0, 120, 200, 5000],
                          labels=["up to 120", "121-200", "over 200"])
df.to_csv("module3_antithoeris/results/hairpin_summary.csv", index=False)

print("Total:", len(df), " Reviewed:", df["reviewed"].sum())
print()
print(pd.crosstab(df["name_group"], df["source"]))
print()
print(pd.crosstab(df["name_group"], df["length_bin"]))
print()
print(df.groupby("name_group")["length"].describe()[["count", "min", "50%", "max"]])
