from Bio import Phylo
t = Phylo.read("results/tree/acrif11.treefile", "newick")
for c in t.get_nonterminals():
    if c.confidence is not None and len(c.get_terminals()) < 12:
        print(round(c.confidence), [x.name for x in c.get_terminals()])
