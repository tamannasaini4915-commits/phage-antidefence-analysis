import pandas as pd
from Bio import AlignIO

a = AlignIO.read("module2_anticbass/results/acb1_aligned.fasta", "fasta")
ids = [r.id.split("|")[1] for r in a]
seqs = [str(r.seq) for r in a]

def ident(s1, s2):
    pairs = [(x, y) for x, y in zip(s1, s2) if x != "-" and y != "-"]
    return 100 * sum(x == y for x, y in pairs) / len(pairs)

m = pd.DataFrame([[ident(s1, s2) for s2 in seqs] for s1 in seqs],
                 index=ids, columns=ids).round(0).astype(int)
print(m.to_string())
print()
others = (m.sum(axis=1) - 100) / (len(m) - 1)
print("Mean identity to the other sequences:")
print(others.round(1).sort_values().to_string())
m.to_csv("module2_anticbass/results/acb1_pairwise_identity.csv")
