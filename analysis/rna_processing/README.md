# RNA at TIGR02436 insertions

These are the analysis steps behind Supplementary Fig. 35 and Supplementary Data 23, as they were run. The figure is redrawn from tables in `figures/inputs` and needs none of these files. The work folder is `$STR_WORK/rna`; copy the scripts to its subfolder `code` before running them. The steps document the analysis as it was carried out; the complete sequence has not been repeated from the start.

| File | What it does |
| --- | --- |
| `steps.py` | All Python steps in the order they were run: search for runs, choice of libraries, joining, 5′ ends, ribosome footprints, expression of neighbors and tables |
| `library_list.txt`, `batch.sh`, `maprun.py` | Runs to map, and the script that downloads and maps one run |
| `csra.py` | Reads runs that are stored with their alignments |
| `rnalib.py` (with `hairpin.c`) | Genes, insertions and hairpin scores of the reference genomes; imported by the others |
| `feat.py`, `agg.py`, `breadth.py` | Coverage and joining of each copy and its matched genes |
| `tex.py` | RNA 5′ ends in native and exonuclease-treated libraries of *B. thetaiotaomicron* |
| `te.py` | Ribosome footprints per transcript in *F. johnsoniae* |
| `nb.py` | Expression of two genes with and without an insertion between them |

`hairpin.c` compiles with `gcc -O3 -shared -fPIC -o hairpin.so hairpin.c`. Versions used: Python 3.11.18, NumPy 2.4.6, pandas 3.1.2, SciPy 1.17.1, pysam 0.24.1, minimap2 2.31, Bowtie 2 2.5.5, fastp 1.4.0, Cutadapt 5.2 and SRA Toolkit 3.4.1.
