import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Bio import Phylo, SeqIO

raw = {r.id: r for r in SeqIO.parse("data/raw/ecoli_anticrispr.fasta", "fasta")}

# Table of tips: length and NCBI name
t = Phylo.read("results/tree/acrif11.treefile", "newick")
print("Tip, length (aa), NCBI name")
for tip in t.get_terminals():
    r = raw.get(tip.name)
    if r is not None:
        name = r.description.split(" ", 1)[1] if " " in r.description else ""
        print(tip.name, len(r.seq), name, sep=" | ")

# Figure with bootstrap support on internal branches
def label(c):
    if c.confidence is not None:
        return str(round(c.confidence))
    return None

fig = plt.figure(figsize=(9, 6))
ax = fig.add_subplot(1, 1, 1)
Phylo.draw(t, axes=ax, do_show=False, branch_labels=label)
ax.set_title("AcrIF11-like proteins in E. coli (unrooted tree, VT model)")
fig.savefig("results/tree/acrif11_tree.png", dpi=300, bbox_inches="tight")
print("Saved results/tree/acrif11_tree.png")
