import re
from Bio import SeqIO

raw = list(SeqIO.parse("data/raw/ecoli_anticrispr.fasta", "fasta"))

va2 = [r for r in raw if "AcrVA2" in r.description]
finq = [r for r in raw
        if re.search(r"finq|fertility inhibition", r.description, re.IGNORECASE)]

SeqIO.write(va2, "data/processed/acrva2.fasta", "fasta")
SeqIO.write(finq, "data/processed/finq.fasta", "fasta")

print("AcrVA2 proteins:", len(va2))
print("FinQ proteins:", len(finq))
