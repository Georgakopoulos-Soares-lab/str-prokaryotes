# Presence and absence of TIGR02436 insertions within species

These are the analysis steps behind Supplementary Fig. 36 and Supplementary Data 24, as they were run. The figure is redrawn from tables in `figures/inputs` and needs none of these files. The first argument of most scripts is the work folder; `tables.py` reads it from the variable `WORKDIR`. The steps document the analysis as it was carried out; the complete sequence has not been repeated from the start.

| File | What it does |
| --- | --- |
| `fetch_asm.py` | Downloads RefSeq assemblies and keeps every copy with 1 kb on both sides |
| `sites.py`, `merge.py` | Places every copy in every assembly of the species, calls sites occupied or empty, and merges entries at the same place |
| `controls.py` | The same for genes of similar length |
| `empties.py` | Cuts the empty version of every site |
| `reads.py`, `calls.py` | Downloads and maps Illumina runs, counts reads across the edges and calls each site |
| `longreads.py` | The same for PacBio and Nanopore runs, with the arms of each molecule |
| `trees.py`, `population.py` | Trees of strains, share of strains with the insertion, and the smallest number of changes |
| `moves.py`, `foreign.py` | Similar insertions at different sites; ends in short reads that lead to another site |
| `aponinum.py`, `new_sites_long.py` | Sites, copies and direct repeats in *Cyanobacterium aponinum* |
| `results.py`, `tables.py` | Summary counts, tables and figure data |

Software: minimap2 2.31, Mash 2.3, BLAST+ 2.17.0, SRA Toolkit 3.4.1, SAMtools 1.25, Python 3.12.16, NumPy 2.5.5, pandas 3.1.2, Biopython 1.88, pysam 0.24.1 and openpyxl 3.1.5.
