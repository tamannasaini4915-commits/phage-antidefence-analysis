from Bio import SeqIO
import pandas as pd
import matplotlib.pyplot as plt

# Read all protein sequences from the FASTA file
records = list(SeqIO.parse("data/raw/ecoli_anticrispr.fasta", "fasta"))

# Collect basic info about each protein
rows = [{"id": r.id, "length": len(r.seq), "description": r.description}
        for r in records]
df = pd.DataFrame(rows)

# Save a table
df.to_csv("results/ecoli_anticrispr_summary.csv", index=False)

# Print a quick summary
print("Number of proteins:", len(df))
print(df["length"].describe())
print("Proteins shorter than 80 aa:", (df["length"] < 80).sum())

# Draw a histogram of protein lengths
df["length"].plot(kind="hist", bins=30)
plt.xlabel("Protein length (amino acids)")
plt.ylabel("Number of proteins")
plt.title("Anti-CRISPR proteins in E. coli (NCBI)")
plt.savefig("results/ecoli_anticrispr_lengths.png", dpi=300)
