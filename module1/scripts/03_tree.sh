set -e
mkdir -p module1/results/tree
python - << 'PY'
import pandas as pd
from Bio import SeqIO
key = lambda i: i.split("|")[1] if "|" in i else i
g = pd.read_csv("module1/results/final_groups.csv")
ids = set(g.loc[g["group"] == "AcrIF11-like", "accession"])
recs = [r for r in SeqIO.parse("data/raw/ecoli_anticrispr.fasta", "fasta")
        if key(r.id) in ids and len(r.seq) >= 80]
SeqIO.write(recs, "module1/results/tree/acrif11_80aa.fasta", "fasta")
print("AcrIF11-like proteins:", len(ids), " kept (80 aa or longer):", len(recs))
PY
rm -rf tmp && mkdir tmp
mmseqs easy-cluster module1/results/tree/acrif11_80aa.fasta module1/results/tree/acrif11_90 tmp --min-seq-id 0.9 -c 0.8
rm -rf tmp module1/results/tree/acrif11_90_all_seqs.fasta
echo "Sequences for the tree:" $(grep -c ">" module1/results/tree/acrif11_90_rep_seq.fasta)
mafft --auto --reorder module1/results/tree/acrif11_90_rep_seq.fasta > module1/results/tree/acrif11_aligned.fasta
iqtree3 -s module1/results/tree/acrif11_aligned.fasta -m MFP -B 1000 -seed 1 --prefix module1/results/tree/acrif11 > /dev/null
python - << 'PY'
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Bio import Phylo
t = Phylo.read("module1/results/tree/acrif11.treefile", "newick")
fig = plt.figure(figsize=(9, 6)); ax = fig.add_subplot(1, 1, 1)
Phylo.draw(t, axes=ax, do_show=False,
           branch_labels=lambda c: str(round(c.confidence)) if c.confidence is not None else None)
ax.set_title("AcrIF11-like proteins in E. coli (unrooted)")
fig.savefig("module1/results/tree/acrif11_tree.png", dpi=300, bbox_inches="tight")
print("Saved module1/results/tree/acrif11_tree.png")
PY
