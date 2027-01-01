# Short tandem repeats in prokaryotic genomes

[![tests](https://github.com/Georgakopoulos-Soares-lab/str-prokaryotes/actions/workflows/tests.yml/badge.svg)](https://github.com/Georgakopoulos-Soares-lab/str-prokaryotes/actions/workflows/tests.yml)
[![Data: 10.5281/zenodo.25866269](https://img.shields.io/badge/data-10.5281%2Fzenodo.25866269-blue)](https://doi.org/10.5281/zenodo.25866269)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)

Code for the article *Short tandem repeats link prokaryotic genome architecture and bacterial adaptation* by Nikol Chantzi and Ilias Georgakopoulos-Soares.

The study surveys short tandem repeats (STRs), perfect repeats of 1-9 bp units, in bacterial and archaeal genomes. It relates their number and length to genome size, growth temperature and gene content, and examines how changes in repeat length alter genes during infection and antibiotic treatment. This repository contains the programs that count STRs, the statistical analyses, and the scripts and input tables of all figures. The figures, Supplementary Data and source data are deposited on [Zenodo](https://doi.org/10.5281/zenodo.25866269).

## Repository structure
| Path | Content |
| --- | --- |
| [`src`](src) | Programs and functions, in C and Python |
| [`analysis`](analysis) | Numbered analysis scripts, and one folder for each analysis that consists of several scripts |
| [`figures`](figures) | One script for each figure, with its input tables in `inputs` |
| [`data`](data) | Porin states of 2,186 *Klebsiella pneumoniae* genomes, reading frames of 431 variable repeats, and the manifest of all data files |
| [`example`](example) | Analysis of three genomes from sequence to result |
| [`notebook`](notebook) | Chronological record of the analysis with its output |
| [`tests`](tests) | Automated tests |
| [`docs`](docs) | [Guide to the code](docs/CODE_GUIDE.md) and [instructions for rerunning the analysis from public data](docs/WORKING_FILES.md) |

## Installation
The code requires Linux (x86-64), GCC and Python 3.13. On Windows, use the Windows Subsystem for Linux.
```
python3.13 -m venv env
source env/bin/activate
pip install -r requirements.txt
make test
```
`make test` compiles the programs and runs the tests, which compare the repeat counters with an independent count on random sequence, compare the gene family model with direct matrix algebra on simulated data, and verify the checksum of every data file. `requirements.txt` fixes the version of every Python package needed for the steps on this page. Analyses that start from genome sequences or sequencing reads also use the packages in `requirements-optional.txt` and the external programs in `environment.yml`.

## Example
```
make example
```
The example runs the core of the analysis on three complete genomes in a few seconds. It counts STRs and the number expected in random sequence of the same dinucleotide composition, identifies STR loci (units of 5-9 bp, at least four copies), assigns each locus to a gene or an intergenic region, and verifies the counts against Supplementary Data 1. [`example/README.md`](example/README.md) describes its input and output.

| Species | Genome size (bp) | STRs | Expected | STR loci | Loci within genes |
| --- | ---: | ---: | ---: | ---: | ---: |
| *Neisseria meningitidis* | 2,272,360 | 832 | 283 | 11 | 4 |
| *Mycoplasmoides genitalium* | 580,076 | 116 | 156 | 1 | 1 |
| *Nitratifractor salsuginis* | 2,101,285 | 615 | 156 | 81 | 24 |

## Reproducing the figures
```
make figures
```
This command draws all 47 figures in about three minutes and writes them to `figures/redrawn`. To draw a single figure, give part of its name: `python figures/make_figures.py Figure_3`. To compare the result with the published figures, unpack the Zenodo archive beside this repository and run
```
FIGURE_REF=../STR_prokaryotes_data/2_Figures/PNG_600dpi python figures/make_figures.py
```
The comparison allows for differences in font rendering of up to 3% of pixels. Images of protein structures are supplied in `figures/inputs/struct`; `figures/render_structures.py` recreates them with PyMOL. The regression estimates in Fig. 1 are stored with the figure inputs, and scripts 27 and 41 compute them.

## Reproducing the published results
Two analyses need only this repository and take less than a minute:
```
python analysis/43_ompk35_and_resistance.py
python analysis/53_reading_frame_control.py
```
| Script | Result |
| --- | --- |
| 43 | Association of the *ompK36* duplication with resistance (Fig. 8b,c, Supplementary Table 5) |
| 53 | Reading frames of variable repeats compared with shuffled frames (Fig. 5a, Supplementary Data 11) |

The following analyses use the Zenodo archive, unpacked beside this repository:
```
DATA=../STR_prokaryotes_data
python analysis/50_repeats_and_patient_outcome.py $DATA
python analysis/52_mismatch_repair_permutation_test.py $DATA/3_Supplementary_Data
python analysis/54_gene_functions_in_evolved_lines.py $DATA/3_Supplementary_Data

SCREEN=$DATA/7_Intermediate_files/gene_screen
python analysis/41_traits_all_species.py $SCREEN new_results/traits
python analysis/37_gene_screen_all_species.py $SCREEN new_results/gene_screen
python analysis/51_sensitivity_of_the_comparative_models.py $SCREEN new_results/sensitivity new_results/gene_screen
```
| Script | Result |
| --- | --- |
| 50 | Repeat states and patient outcome (Supplementary Fig. 31, Supplementary Data 21) |
| 52 | Permutation test of mismatch repair in evolved *Escherichia coli* (Supplementary Data 13) |
| 54 | Functional categories of genes with repeat changes in evolved *E. coli* (Supplementary Data 13) |
| 41 | Regressions on genome size, growth temperature and gene classes (Fig. 1d,e) |
| 37 | Screen of gene families in 24,891 species (Fig. 2a-c, Supplementary Data 18) |
| 51 | Sensitivity of the comparative models (Supplementary Data 25) |

Script 37 requires 12 GB of memory and 15 to 30 minutes on four processors; the others take a few minutes or less. Scripts 37, 41 and 51 reproduce the published estimates for gene families, repair genes and genome traits. The deposited input omits the KEGG gene groups, which cannot be redistributed. This changes the reference set for the enrichment tests of gene groups: 16 of the 17 significant associations of the remaining groups are retained, and the association of DNA integration with G/C tracts changes from *q* = 0.04 to *q* = 0.07.

## Rerunning the analysis from public data
The [guide to the code](docs/CODE_GUIDE.md) gives the script behind each figure, table and data set. Some scripts read intermediate files that are not deposited because of their size:

| Intermediate files | Scripts that read them | Origin |
| --- | --- | --- |
| `clinical`: repeat lengths in the genomes of eight pathogens | 33, 35, 39, 40, 44, 46, `transport_gene_contractions`, `patient_outcome` | Scripts 32, 34, 38 and 39, from the assemblies listed in Supplementary Data 16 and 17 |
| `reads`: repeat lengths in public sequencing runs | 47, 49, `transport_gene_contractions` | Scripts 44 to 46 |
| `csv`: tables of genomes, loci and insertions | `insertion_mobility`, `known_transposons` | Notebook and script 22 |
| `panelgenes.npz`: genes and repeats of 11,900 complete genomes | 17, 19, 22, 28, `insertion_mobility`, `str_loci_origin` | Script 10 |
| `.cache`: repeat counts, annotation and species tables | 10 to 32 and 38 | Notebook and the preceding scripts |

[docs/WORKING_FILES.md](docs/WORKING_FILES.md) describes how to rebuild each of them, the sources and versions of all public data, and the configuration of the work folder through the environment variable `STR_WORK`. The complete analysis reads several terabytes of public sequence data.

## Data files
[`data/MANIFEST.tsv`](data/MANIFEST.tsv) lists every data file in this repository with its size, SHA-256 checksum, format, content, source and the scripts that use it; `python data/check_manifest.py` verifies the files. Tables are stored as CSV or TSV, and structured figure inputs as NumPy archives (`.npz`) without pickled objects. `python figures/inputio.py <file>` prints the content of an archive.

## License
The code is released under the [MIT License](LICENSE). Data from other providers remain subject to their own terms: genome sequences and annotation from NCBI RefSeq, protein structures from the RCSB Protein Data Bank and the AlphaFold Protein Structure Database (CC BY 4.0). Data from KEGG, DEG, DoriC and ISfinder are not included and can be obtained from the providers.

## Use of artificial intelligence
Claude (Anthropic) and ChatGPT (OpenAI) generated and executed analysis code under the direction of the authors.
