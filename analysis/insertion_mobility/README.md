# Movement of the insertions between hosts

These are the analysis steps behind Supplementary Figs. 32 to 34 and Supplementary Data 22, as they were run. The figures are redrawn from tables in `figures/inputs` and need none of these files. `/work/mobility` stands for the work folder of the original machine; the scripts expect to lie in its folder `s`. They have not been rerun from the start in this form. To run one elsewhere, make a copy with your own folder: `python src/set_work_folder.py <work folder> <new folder for the scripts>`.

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
