import re
import pandas as pd
from Bio import SeqIO

path = "module2_anticbass/data/anticbass_uniprot.fasta"
recs = list(SeqIO.parse(path, "fasta"))

rows = []
for r in recs:
    d = r.description
    rows.append({
        "id": r.id,
        "accession": r.id.split("|")[1],
        "reviewed": r.id.startswith("sp|"),
        "name": re.search(r"\s(.+?) OS=", d).group(1),
        "organism": re.search(r"OS=(.+?) OX=", d).group(1),
        "length": len(r.seq),
    })
df = pd.DataFrame(rows)
df.to_csv("module2_anticbass/results/anticbass_summary.csv", index=False)
print(df[["accession", "name", "organism", "length"]].to_string(index=False))

keep = [r for r in recs if "portal" not in r.description.lower()]
SeqIO.write(keep, "module2_anticbass/data/anticbass_core.fasta", "fasta")
print("\nKept:", len(keep), " Set aside:", len(recs) - len(keep))
