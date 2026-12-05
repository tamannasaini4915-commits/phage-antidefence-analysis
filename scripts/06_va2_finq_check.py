import pandas as pd

cols = ["query", "target", "pident", "alnlen", "evalue", "bits", "qcov", "tcov"]
df = pd.read_csv("results/va2_vs_finq.tsv", sep="\t", header=None, names=cols)

# Best hit per AcrVA2 protein
best = df.sort_values("bits", ascending=False).drop_duplicates("query")
strong = best[(best["pident"] >= 90) & (best["qcov"] >= 0.8)]

total = len([l for l in open("data/processed/acrva2.fasta") if l.startswith(">")])
print("AcrVA2 proteins in file:", total)
print("With a FinQ match:", len(best))
print("With a strong FinQ match (>=90% id, >=80% coverage):", len(strong))

with_match = set(best["query"])
no_match = [l[1:].split()[0] for l in open("data/processed/acrva2.fasta")
            if l.startswith(">") and l[1:].split()[0] not in with_match]
print("AcrVA2 proteins with NO FinQ match:", len(no_match))
print(no_match)

best.to_csv("results/va2_vs_finq_besthits.csv", index=False)
