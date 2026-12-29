# Short tandem repeats in prokaryotic genomes

Code for the paper *Short tandem repeats concentrate in accessory genes and recurrently alter drug transport in bacterial pathogens* by Nikol Chantzi and Ilias Georgakopoulos-Soares.

This repository holds the programs that count short tandem repeats (STRs), the statistics, the script and input tables of every figure, and the record of the analysis. The larger data are on Zenodo: **https://doi.org/DATA_DOI**

## Contents
| Folder | What it holds |
| --- | --- |
| `src` | Programs and functions |
| `analysis` | Numbered scripts, one per part of the analysis |
| `figures` | One script per figure, with the tables it needs in `inputs` |
| `data/ompk35` | State of the porins OmpK35 and OmpK36 in 2,186 *K. pneumoniae* genomes, with distances between genomes |
| `notebook` | Every analysis step in the order it was run, with its printed output |
| `tests` | A quick check of both repeat counters that needs no data |

## Install and test
Linux, gcc and Python 3.12 or later (3.13 was used). On Windows, use WSL.
```
python -m venv env
source env/bin/activate
pip install -r requirements.txt
make test
```
`make test` compiles the counters and compares both with a plain count on random sequence. `make others` compiles the programs of the later analyses. The draft counter (`agg.c`) uses AVX-512 where the processor has it and slower plain C elsewhere, with the same counts. Protein clustering needs MMseqs2. The TIGR02436 scripts also need US-align, ViennaRNA, MAFFT, PyHMMER and Pyrodigal.

## Redraw the figures
```
python figures/make_figures.py
python figures/make_figures.py Figure_3
```
The first line draws all 37 figures in about three minutes; the second draws only figures whose name contains the text. The files go to `figures/redrawn`. To compare each with the published picture, unzip the data from Zenodo beside this repository and set `FIGURE_REF`:
```
FIGURE_REF=../STR_prokaryotes_data/2_Figures/PNG_600dpi python figures/make_figures.py
```
Letters can be rendered slightly differently, in up to 3% of pixels. The protein pictures are read from `figures/inputs/struct`. To change a view, install PyMOL (`pip install pymol-open-source-whl`) and run `python figures/render_structures.py`. Fig. 1 uses stored regression results, because the models need the full tree; `src/strlib.py` recomputes them.

The input tables ending in `.pkl` are Python pickle files, which can run code when opened. Open only copies that come from this repository.

## Recompute published numbers
This needs only the repository (half a minute):
```
python analysis/43_ompk35_and_resistance.py
```
It gives the comparison of the *ompK36* duplication with resistance (Fig. 8b,c, Supplementary Table 5). The next lines need the data from Zenodo, unzipped beside this repository:
```
DATA=../STR_prokaryotes_data
python $DATA/7_Intermediate_files/check_case_studies.py
python analysis/35_further_pathogens_results.py $DATA
python analysis/40_genes_that_gain_and_lose_units.py $DATA/7_Intermediate_files/clinical new_results/repeat_change
python analysis/37_gene_screen_all_species.py $DATA/7_Intermediate_files/gene_screen new_results/gene_screen
```
The last one takes about 17 minutes and 10 GB of memory. The public data leave out the lists that assign genes to KEGG groups, so scripts 37 and 40 give the results for gene families, repair genes, gene classes and Gene Ontology groups, but not for KEGG groups. The KEGG results are in Supplementary Data 18.

## Programs in src
| File | Task |
| --- | --- |
| `strscan.c`, `scanlib.py`, `bulk.py` | Count STRs in finished replicons, with a simulated expectation, and save the position and flanks of each tract |
| `agg.c`, `agglib.py`, `refseq_all.py`, `gtdb_reps.py` | Count STRs per assembly in RefSeq drafts and GTDB representatives, with a closed-form expectation |
| `gff.py`, `gff_draft.py`, `fna.py`, `fetch.py`, `window.py` | Download annotation, sequences and proteins; `window.py` keeps base counts in 5 kb windows |
| `gffparse.py`, `genes2.py`, `build.py`, `genecls.py` | Parse annotation, assign repeats to genes, sort genes into 22 classes |
| `pic.c`, `strlib.py` | Phylogenetic regression by independent contrasts, with errors robust to clade |
| `genescreen.py` | Phylogenetic mixed model for gene families, single genes and groups of genes, with the gene content of each species as random effect |
| `cases.py`, `caselib.py` | Case studies: protein clusters, tract matching, gene state, ancestry and mixed models |
| `pathways.py` | Sort Gene Ontology processes into 43 pathways by name |
| `keggfetch.py` | Download KEGG gene assignments and the matching RefSeq annotation |
| `readcheck.py`, `readscan.c` | Count repeat-tract lengths in raw reads between exact flanks |
| `loci_mod.py`, `hairpin.c`, `empty_site.c` | Sequence around TIGR02436 genes and controls, pairing of the two sides, and alignment with the empty site |
| `hbmod.py`, `arrays.c` | Find TIGR02436 in MGnify genomes and assembled metagenomes, and count arrays |
| `famloci.py`, `hpscreen.py`, `hpscreen.c`, `hypscreen.py` | Hairpin arms and arrays around every gene of 2,918 genomes, and clusters of unnamed proteins |
| `ingene.py`, `pfamscan.py` | Arrays inside genes, and Pfam domains of unnamed proteins |
| `afdb.py`, `afrep.py`, `ribbon.py` | Fetch AlphaFold proteomes, map repeats on them and draw structures |
| `gutreads.py`, `gutreads2.py`, `readscan15.c` | Distances between flanks in raw reads of gut samples |
| `accessory.py`, `accessory2.py` | Protein clusters, core and accessory genes and their repeats in twelve species |
| `cryptic.py`, `whocat.py`, `kin.py` | Variant calls of the CRyPTIC isolates, tables of the WHO mutation catalogue, and decomposition of the kinship matrix |
| `clinscan.py`, `clinscan.c` | Length of every reference repeat and a 31-mer sketch in downloaded assemblies |
| `healthscan.py` | As `clinscan.py`, for the six further pathogens: appends each genome to one file, and can keep matches to a pattern (loop 3 of *ompK36*) |
| `readconfirm.py` | Counts the length of one repeat in raw Illumina reads, one isolate per lineage |
| `oriter.py` | Origin and terminus from GC skew, and position along the chromosome |
| `natfig.py` | Shared figure style |

## Where each result comes from
Every figure is drawn by the script of the same number in `figures/scripts`. The analysis behind it is in:

| Result | Code |
| --- | --- |
| Fig. 1a–c, Supplementary Figs. 1–3, 4b, 5 and 6 | `notebook`, `analysis/27_final_figures_and_tables.py` |
| Fig. 1d,e | `analysis/41_traits_all_species.py` |
| Supplementary Fig. 7 | `analysis/12_case_studies.py`, `14_classes_between_species.py` |
| Fig. 2a–c, Supplementary Figs. 4a, 11a,b, 14, 15b and 16b, Supplementary Data 18 | `analysis/37_gene_screen_all_species.py` with `src/genescreen.py` |
| Fig. 2d–f, Supplementary Fig. 17, Supplementary Data 18 | `analysis/38_read_repeats.py`, `39_recent_changes.py`, `40_genes_that_gain_and_lose_units.py` |
| Supplementary Figs. 8–10, 11c, 12 and 13 | `notebook` |
| Earlier separate screens (Supplementary Data 7, 9 and 12) | `analysis/11_presence_screens.py`, `28_repair_uptake_pathways.py`, `17_pathways_origin.py`, `19_kegg_restriction.py` |
| Fig. 3, Supplementary Figs. 18–20 | `analysis/22_tigr02436_finished_genomes.py`, `23_tigr02436_human_body.py`, `24_families_that_mark_insertions.py`, `26_gut_raw_reads.py` |
| Fig. 4, Supplementary Fig. 21 | `analysis/29_core_and_accessory_genes.py` |
| Share of accessory families against array number | `analysis/33_recurrent_repeats_and_open_genomes.py` |
| Fig. 5a–c, Supplementary Fig. 25 | `analysis/12_case_studies.py`, `15_figures_7_8.py`, `21_raw_reads.py` |
| Fig. 5d,e | `analysis/25_repeats_in_protein_structures.py` |
| Supplementary Figs. 15a,c,d and 16a | `analysis/17_pathways_origin.py`, `19_kegg_restriction.py`, `20_essential_origins.py` |
| Supplementary Figs. 22–24 | `analysis/10_gene_classes.py`, `13_origin_terminus.py`, `17_pathways_origin.py`, `19_kegg_restriction.py` |
| Fig. 6, Supplementary Fig. 26, Supplementary Data 15 | `analysis/31_repeats_and_drug_resistance.py` |
| Fig. 7a–d, Supplementary Fig. 27 | `analysis/32_repeat_contractions_in_two_infections.py` |
| Fig. 7e,f, Supplementary Fig. 28 | `analysis/33_recurrent_repeats_and_open_genomes.py`, `32_repeat_contractions_in_two_infections.py` |
| Opening of the porin (Fig. 8a) | `figures/render_structures.py pore_copies`, then `analysis/36_porin_opening.py` |
| Fig. 8b,c, Supplementary Table 5, Supplementary Data 19 | `analysis/42_read_ompk35.py` reads both porins in 2,186 public assemblies; `43_ompk35_and_resistance.py` makes the tests |
| Fig. 8d–f, Supplementary Fig. 29, Supplementary Data 17 | `analysis/35_further_pathogens_results.py`; genomes chosen and read by `34_further_pathogens.py` with `src/healthscan.py`; raw reads by `src/readconfirm.py` |
| Supplementary Data, Source Data | `analysis/16_supplementary_and_source_data.py`, `18_final_tables_and_word_files.py`, `27_final_figures_and_tables.py`, `30_final_numbering_and_tables.py` |

## Rerun the whole analysis
1. Set `CS_WORKDIR` to a work folder and copy `src` to `$CS_WORKDIR/.cache/ncbi/src`. Compile there as in the `Makefile`.
2. Run the notebook from the top, or unpack the working files (`7_Intermediate_files/restore.py` in the Zenodo data) and start at step 3.
3. Run `analysis/00_setup.py`, then the numbered scripts, in one Python session.

The scripts are the original analysis steps, not a command-line tool. They share variables and contain some progress checks. Paths that begin with `/work/` stand for folders of the original machine: `/work/results` for output, `/work/str-prokaryotes` for this repository, `/work/STR_prokaryotes_data` for the Zenodo data, and `/work/uploads` for two archives of an earlier study that four early notebook steps read and that are not included. The full run reads several terabases of sequence from NCBI and GTDB and was not repeated from the start. NCBI refuses more than a few requests per second, so the download scripts take a rate as argument; we used 3.

The notebook also records steps that were later corrected. Where the notebook and the numbered scripts differ, the numbered scripts give the final version. Scripts 10 to 32 and the corresponding part of the notebook keep the figure and sheet numbers in use when they ran; `figures/FIGURE_NUMBERS.csv` translates the last of these into the final numbers. Scripts 33, 35, 37, 39 to 41 and 43 are complete programs that run by themselves; 42 is a complete program that downloads its input. The notebook does not contain 42 and 43, which were added later. In code and file names, *finished* stands for complete genomes, and *new species* for species represented by draft genomes only.

## Data versions
RefSeq release 238, NCBI assembly summary of 27 December 2026, GTDB release 232, KEGG of 27 December 2026, DEG 15, DoriC 14 (12 October 2026), European Nucleotide Archive runs listed in Supplementary Data 11, LTEE-Ecoli v2.0.1 (master branch, 27 December 2026), CRyPTIC release of June 2022 with the table of 17 September 2024, WHO mutation catalogue 2023 (GitHub, 28 December 2026), mtrC-GWAS (GitHub, 28 December 2026), NCBI Pathogen Detection PDG000000032.738, PDG000000036.1875, PDG000000012.2621, PDG000000010.2041 and .2042, PDG000000097.490, PDG000000074.802, PDG000000073.1366 and PDG000000139.231.

## Where the public data come from
| Source | Used for |
| --- | --- |
| NCBI RefSeq, GenBank and Datasets (ftp.ncbi.nlm.nih.gov, api.ncbi.nlm.nih.gov) | Genomes, annotation, assembly summaries, Pathogen Detection tables |
| GTDB (data.gtdb.ecogenomic.org) | Representative genomes, trees and taxonomy |
| European Nucleotide Archive (ftp.sra.ebi.ac.uk) | Raw reads |
| MGnify and UHGG (ftp.ebi.ac.uk) | Human-body genomes and assembled metagenomes |
| CRyPTIC (ftp.ebi.ac.uk) and WHO mutation catalogue (GitHub) | *M. tuberculosis* variants and drug resistance |
| mtrC-GWAS (GitHub) | *N. gonorrhoeae* resistance and infection site |
| AlphaFold Database, UniProt, Pfam, RCSB PDB | Protein structures and domains |
| KEGG, DEG, DoriC | Pathways, essential genes, replication origins |
| BacDive (through a formatted copy on Zenodo), bacteria-archaea-traits (GitHub), the growth-temperature set of Engqvist | Growth temperature, pH, salinity, oxygen use, doubling time |
| LTEE-Ecoli (GitHub) | Mutations of the long-term evolution experiment |

The exact address of every file is in the notebook or script that fetches it.

## Data from others
KEGG, DEG and DoriC files, and the lists that assign genes to KEGG groups, are not included. Obtain them from their providers; `src/keggfetch.py` fetches the KEGG assignments. The KEGG web service is for academic users.

## Use of artificial intelligence
Claude (Anthropic) generated and executed analysis code under the direction of the authors. Some notebook steps call its helper functions for figure style and literature lookup, which are not needed for the results.

## How to cite
See `CITATION.cff`, or use *Cite this repository* on GitHub.
