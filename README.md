# Phage anti-defence proteins: comparative analysis

Project goal: compare phage proteins that overcome bacterial defence systems.
This repository is built module by module.

## Module 1: anti-CRISPR (Acr) proteins in E. coli (in progress)

### Question
Which anti-CRISPR-annotated proteins occur in E. coli records in NCBI,
how many distinct sequences are there, and does the annotation hold up?

### Data
- NCBI Protein search: anti-CRISPR AND "Escherichia coli"[porgn] NOT partial
- 1,337 proteins downloaded (FASTA), December 2026
- Reference: AcrVA2 structure from Moraxella bovoculi (UniProt A0A7M4DUH0,
  PDB 7CI1/7CI2). This is a structural record; the original activity paper
  is Marino, Nicole D et al. “Translation-dependent degradation of cas12 mRNA triggered by an anti-CRISPR.” Nature vol. 654,8119 (2026): 771-776. doi:10.1038/s41586-026-10440-8

### Methods
1. Length summary and histogram (Biopython, pandas, matplotlib)
2. Name filter (anti-CRISPR, Acr, Aca): 127 proteins, 116 at 80 aa or longer
3. MMseqs2 clustering: 116 proteins fall into 19 clusters at 90% identity
4. Name-versus-sequence checks: AcrVA2-labelled proteins were compared with
   FinQ-labelled proteins and with the Moraxella reference
5. MMseqs2 clustering of all 1,337 proteins at 50% identity (35 clusters)
6. InterPro (web, search by sequence) on the representative of selected clusters

### Results
Most of the 1,337 hits were not recognisable anti-CRISPR names. Groups after
clustering at 50% identity:

| Group | Proteins | Evidence |
|---|---|---|
| AcrVA2-like | 746 | 724 in clusters whose representative has the AcrVA2-like family match (InterPro IPR058915); 22 grouped by name only |
| AcrIF11-like | 371 | 343 in a cluster whose representative has the AcrIF11-like family match (IPR058829); 28 by name only |
| Aca regulators | 15 | name only |
| No family match | 126 | representative of the largest cluster: "None predicted" in InterPro |
| Untested | 79 | small clusters, mostly "hypothetical protein" |

Main findings:
- Names alone were unreliable. Proteins named FinQ, "hypothetical protein"
  and AcrVA2 can belong to the same sequence family.
- Pairwise sequence search missed some family links that InterPro profile
  models found.
- Repeated copies dominate the data, so counts of records overstate the
  number of distinct proteins.

### Limitations
- Family membership is not anti-CRISPR activity. No activity was tested here.
- Only one representative per cluster was checked with InterPro; other
  members are assumed to match because they share at least 50% identity over
  70% of their length.
- Labels come from automatic NCBI annotation.
- 79 proteins and several small clusters are untested.
- The experimental paper showing AcrVA2 activity is not yet cited.

### Repository layout
- data/raw: downloaded sequences
- data/processed: filtered sequences
- scripts: numbered analysis scripts (01 to 15), run in order
- results: tables, clusters and figures

## Next steps
- Test the remaining AcrIF11 and Aca clusters
- Add published AcrIF11 and AcrVA2 activity references
- Alignments and phylogenetic trees per family
- Modules for anti-restriction, anti-CBASS and anti-Thoeris proteins

### AcrIF11-like tree
13 representative sequences (90% identity clusters of the 360 AcrIF11-like
proteins of 80 aa or longer) were aligned with MAFFT and a maximum-likelihood
tree was built with IQ-TREE 3 (VT model, 1,000 ultrafast bootstraps).
Figure: results/tree/acrif11_tree.png. The tree is unrooted. Two groups have
strong support (97 and 98); the order of the middle branches has weak support
(under 60). Shorter sequences may be placed less reliably.
