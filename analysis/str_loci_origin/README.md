# Origin of the STR loci in genomes with TIGR02436

These steps make Supplementary Fig. 39 and Supplementary Data 28. The figure is redrawn from `figures/inputs/str_origin_*.csv` and needs none of them.

| File | What it does |
| --- | --- |
| `shared.py` | Loads the genes and repeats of the 11,900 complete genomes |
| `1_place_loci.py` | Finds the STR loci within 300 bp of TIGR02436 and GxxExxY and counts loci by distance from the genes and from control genes |
| `2_get_genomes.py` | Downloads the 3,851 genomes with TIGR02436 or of the same genera from NCBI (about 4 GB); a number at the end limits the download |
| `3_read_units.py` | Reads the unit, the flanks and the complementary units near every STR locus from the genomes |
| `4_compare.py` | Counts loci that share a unit, compares genomes with others of the same genera and writes the tables and figure inputs |

Run them in this order, each with the same two folders:

```
python 1_place_loci.py TABLES WORK
```

`TABLES` holds `panelgenes.npz` (genes and repeats of each genome, written by `analysis/10_gene_classes.py`) and `final2.pkl` (the table of the 11,900 genomes that `analysis/00_setup.py` loads; these steps use its assembly accession, `gtdb_taxonomy`, `organism_name` and `ftp_path`). Neither file is in this package; the gene table archive at Zenodo holds the contents of `panelgenes.npz` in a compact form (`panelgenes_compact.npz.xz`). `WORK` receives the results. Steps 1 and 4 take less than a minute each. Random numbers have fixed seeds, so results are the same on each run. Intervals come from 300 samples of genomes (distance) or 1,000 samples of genera.

Software: Python 3 with NumPy and pandas.
