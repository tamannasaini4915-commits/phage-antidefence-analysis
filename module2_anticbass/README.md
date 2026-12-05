# Module 2: anti-CBASS proteins from E. coli phages (in progress)

## Data
UniProt search: protein name "anti-CBASS", virus host E. coli (taxon 562).
13 proteins downloaded 5 December 2026; 12 kept (one "putative portal
protein" from phage T1 was set aside because its name is not anti-CBASS).

## Methods
- Table of names, organisms and lengths
- MAFFT alignment of the 11 Acb1 proteins; pairwise identity over aligned positions
- MMseqs2 clustering at 90% (5 clusters) and 50% (4 clusters) identity
- InterPro (web, search by sequence) on T4, RB49 and RB16 Acb1 and on T4 Acb2

## Results
- 11 proteins are named Acb1 (151 to 173 aa). Eight are 99 to 100% identical
  (T4, T2, T6, RB3, RB18, RB27, RB51, AR1), RB69 is about 86% identical to
  that group, RB49 about 47% and RB16 about 40%.
- T4, RB49 and RB16 Acb1 each carry an Acb1-like domain (Pfam PF23474) and a
  LigT-like fold (SSF55144) in InterPro.
- Acb2 (88 aa) has no Acb1 domain; InterPro lists Acb2_Tad1_hairpin.

## Limitations
- Only proteins already named in UniProt are included; unannotated Acb1-like
  genes in phage genomes are not covered.
- Domain match is not activity; nothing here tests CBASS inhibition.
- InterPro was run on 4 of 12 sequences.
- Pairwise identity at 33 to 48% is less certain.
