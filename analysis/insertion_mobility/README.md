# Movement of the insertions between hosts

These are the analysis steps behind Supplementary Figs. 32 to 34 and Supplementary Data 22, as they were run. The figures are redrawn from tables in `figures/inputs` and need none of these files. The work folder is `$STR_WORK/mobility`; copy the scripts to its subfolder `s` before running them. The steps document the analysis as it was carried out; the complete sequence has not been repeated from the start. The input of each step is described in [docs/WORKING_FILES.md](../../docs/WORKING_FILES.md).

| File | What it does |
| --- | --- |
| `steps.py` | All steps in the order they were run: choice of genomes, closest relatives, trees, empty sites, arms, structures, regressions and tables. Steps that failed or only drew figures are left out |
| `dl.py` | Downloads the genomes |
| `extract.py` | Reads every copy of the three families with 1,500 bp on either side |
| `strain.py` (with `sw.c`) | Looks up each site in other strains of the species and finds the ends of the insertion |
| `noncds.py` | Finds shorter copies that keep both ends but no intact gene |
| `pdbget.py` | Downloads chains of the Protein Data Bank for the structure search |
| `cf.py` | Runs ColabFold on a computer without a graphics card |

The six predicted structures (AlphaFold2), named by family and genus, are in `Supplementary_Data_22_predicted_structures` beside the Supplementary Data.

`sw.c` compiles with `gcc -O3 -march=native -shared -fPIC -o sw.so sw.c`. The steps need NumPy, SciPy, pandas, ETE 3, Biopython, DIAMOND, MMseqs2, MAFFT, trimAl, FastTree, BLAST+, HMMER, ColabFold, Foldseek and US-align.
