from Bio import SeqIO

records = list(SeqIO.parse("data/processed/ecoli_acr_filtered.fasta", "fasta"))
kept = [r for r in records if len(r.seq) >= 80]

SeqIO.write(kept, "data/processed/ecoli_acr_min80.fasta", "fasta")
print("Before:", len(records))
print("After removing proteins shorter than 80 aa:", len(kept))
