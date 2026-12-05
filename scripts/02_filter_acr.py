import re
from Bio import SeqIO
import pandas as pd
import matplotlib.pyplot as plt

pattern = re.compile(r"anti-?CRISPR|\bAcr[A-Z]|\bAca\d", re.IGNORECASE)

def get_family(desc):
    m = re.search(r"(Acr[A-Z]+\d+)", desc)
    if m:
        return m.group(1)
    if re.search(r"\bAca\d", desc):
        return "Aca (regulator)"
    return "other"

records = list(SeqIO.parse("data/raw/ecoli_anticrispr.fasta", "fasta"))
kept = [r for r in records if pattern.search(r.description)]

rows = [{"id": r.id, "length": len(r.seq),
         "family": get_family(r.description),
         "description": r.description} for r in kept]
df = pd.DataFrame(rows)

SeqIO.write(kept, "data/processed/ecoli_acr_filtered.fasta", "fasta")
df.to_csv("results/ecoli_acr_filtered_summary.csv", index=False)

print("Total proteins in raw file:", len(records))
print("Kept after filtering:", len(df))
print()
print(df["family"].value_counts())
print()
print(df.groupby("family")["length"].describe()[["count", "min", "mean", "max"]])

for fam, sub in df.groupby("family"):
    plt.hist(sub["length"], bins=20, alpha=0.7, label=fam)
plt.xlabel("Protein length (amino acids)")
plt.ylabel("Number of proteins")
plt.title("Anti-CRISPR proteins in E. coli, by family")
plt.legend()
plt.savefig("results/ecoli_acr_filtered_lengths.png", dpi=300)
