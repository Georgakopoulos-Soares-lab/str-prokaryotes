# Known transposons at the insertions

These are the analysis steps behind Supplementary Fig. 38 and Supplementary Data 27, as they were run. The figure is redrawn from tables in `figures/inputs` and needs none of these files. The work folder is `$STR_WORK/mobility`. The steps document the analysis as it was carried out; the complete sequence has not been repeated from the start. The input of each step is described in [docs/WORKING_FILES.md](../../docs/WORKING_FILES.md).

| File | What it does |
| --- | --- |
| `moblib.py` | Reads genomes and the ISfinder sequences, compares element ends, finds direct repeats and reading frames |
| `endscan1.py` | Finds pairs of ends like those of the *C. aponinum* insertions in a genome |
| `tipscan.py`, `tnpends.py` | Compare the sequence beside a gene with transposon ends, and find inverted repeats with a direct repeat outside |
| `permutation_test.py` | Compares the matches with 200 random permutations of the transposon ends. It needs a table with the sequence of every locus and the ISfinder files, which are not in this package |
| `isl3scan.py` | Finds pairs of ISL3 ends in a genome |
| `steps.py` | All steps: ends in *C. aponinum*, search of ISfinder and of other genomes, first test against six arrangements of the ends, replaced by `permutation_test.py`, neighboring genes, ISL3, IS5 and IS630 transposons, searches of reads, tables |

`steps.py` starts from the insertions found in `../insertion_mobility` and the assemblies of `../insertion_polymorphism`. The ISfinder sequences and table (5,970 elements) must be obtained from ISfinder. In `steps.py`, 11,534 genes were scanned: 11,461 insertions and 73 genes of the accessory protein Avd of diversity-generating retroelements.

Software: Python 3 with NumPy, pandas and Biopython, BLAST+, a C compiler and the SRA Toolkit.
