# Rerunning the analysis from public data

The Zenodo deposit holds the figures, the Supplementary Data, the source data and the inputs of the gene family screen. The larger files between the public genomes and these results are not deposited. This document describes how to rebuild each of them. All sources are public.

## Work folder
Every script that writes or reads working files uses one folder, set by the environment variable `STR_WORK`; without it, the folder `work` in the current directory is used.
```
export STR_WORK=/path/to/work
mkdir -p "$STR_WORK/.cache/ncbi" "$STR_WORK/results"
make all others
cp -r src "$STR_WORK/.cache/ncbi/src"
ln -s "$PWD" "$STR_WORK/str-prokaryotes"
ln -s /path/to/STR_prokaryotes_data "$STR_WORK/STR_prokaryotes_data"
```
| Folder in `STR_WORK` | Content |
| --- | --- |
| `.cache/ncbi` | Counts, annotation and tables of the notebook and of scripts 00 to 30 |
| `.cache/clin`, `.cache/health` | Clinical genomes (scripts 31, 32 and 34) |
| `results` | Output tables |
| `mobility`, `outcome`, `rna` | Folders `insertion_mobility` and `known_transposons`, `patient_outcome`, and `rna_processing` of `analysis` |
| `str-prokaryotes`, `STR_prokaryotes_data` | Links to this repository and to the unpacked Zenodo deposit |

Complete programs that read the Zenodo deposit look for it beside this repository, in `../STR_prokaryotes_data`, or in the folder named by `STR_DATA`. External programs are listed with their versions in `environment.yml`, and further Python packages in `requirements-optional.txt`.

## How to rebuild each file
### Repeat counts, species tables and gene tables
1. Run the notebook from the step *Test access to NCBI, ENA, GTDB and KEGG* on. It downloads the RefSeq bulk files, the GTDB tables and the annotation, and counts the repeats with `src/bulk.py`, `src/refseq_all.py` and `src/gtdb_reps.py`. It writes, among others, `Rp0.pkl`, `FT.pkl`, `CG.pkl`, `final2.pkl` and `integ.pkl`.
2. Run `analysis/00_setup.py` and then scripts 10 to 30 in the same Python session. Script 10 writes `panelgenes.npz`, the table of 48 million genes and 5.8 million repeats in 11,900 complete genomes.
3. The notebook writes the tables of genomes, loci and insertions to `7_Intermediate_files/csv`; those of TIGR02436 come from script 22.

These steps read several terabytes of sequence and annotation. NCBI accepts only a few requests per second from one address; the download scripts take the rate as an argument, and we used 3.

### Repeat lengths in clinical genomes (`7_Intermediate_files/clinical`)
1. Scripts 32 (*N. gonorrhoeae* and *P. aeruginosa*) and 34 (six further pathogens) choose the genomes from NCBI Pathogen Detection and, for *N. gonorrhoeae*, the mtrC-GWAS collection, list the repeats of each reference genome and read every assembly with `src/clinscan.py` and `src/healthscan.py`. The accessions are in Supplementary Data 16 and 17.
2. `repeat_lengths_<species>.npz` collects the result: `assembly`, `lengths` (one row per genome and one column per reference repeat, in bases; 255, repeat not found; 254, different sequence after the repeat; 253, two lengths found) `neighbors` (row numbers of the closest genomes, from the shared 31-mers) and, for *N. gonorrhoeae* and *P. aeruginosa*, `distance`. The repeats of these two species are listed in the same order in `repeats_FA1090.csv.gz` and `repeats_PAO1.csv.gz`; the files of the other six species contain their own list (`position`, `unit`, `reference_copies`, `gene`, `locus_tag`, `place`).
3. `python analysis/38_read_repeats.py "$STR_WORK/.cache" <clinical folder>` writes `all_repeats_<species>.npz` and `repeat_events.csv.gz`.
4. `python analysis/39_recent_changes.py <clinical folder>` writes `recent_changes.csv.gz`.
5. `product_groups.csv.gz`, which script 40 reads, assigns protein names to KEGG and Gene Ontology groups. KEGG assignments come from `src/keggfetch.py`.

### Repeat lengths in sequencing reads (`7_Intermediate_files/reads`)
```
python analysis/44_raw_reads_of_lineages.py "$STR_WORK/lineages"
python analysis/45_porins_in_isolates_with_only_reads.py "$STR_WORK/porins"
python analysis/46_pseudomonas_isolates_with_only_reads.py select "$STR_WORK/pseudomonas"
python analysis/46_pseudomonas_isolates_with_only_reads.py scan "$STR_WORK/pseudomonas"
python analysis/47_pseudomonas_replication.py "$STR_WORK/pseudomonas"
```
Scripts 44 and 46 need the folder `clinical`. The runs are listed in Supplementary Data 20.

### Analyses that download their own input
| Code | Input |
| --- | --- |
| `analysis/42_read_ompk35.py` | 2,186 *K. pneumoniae* assemblies (12 GB, read once and not kept); its output is in `data/ompk35` |
| `analysis/insertion_polymorphism` | RefSeq assemblies and sequencing runs listed in Supplementary Data 24 |
| `analysis/rna_processing` | RNA sequencing runs in `library_list.txt` and Supplementary Data 23 |
| `analysis/patient_outcome` | Assemblies, runs and metagenomes listed in Supplementary Data 21 |
| `analysis/str_loci_origin` | 3,851 genomes (4 GB), with `panelgenes.npz` and `final2.pkl` from above |

### Two archives of an earlier study
Early notebook steps (from *COG functional categories of repeat-disrupted genes against opportunity* to *Classify repeats by primitive unit*) read two archives of tables from an earlier study by the authors, `Prokaryotic_genome_size_complete_analysis.zip` and `Gene_environment_supplement.zip`. Neither is needed to reproduce the published results:

- From the first, the published results use only the assignment of *E. coli* genes to COG functional categories (Supplementary Data 13, sheet `Categories`). The category of every gene is in column `COG_category` of the sheet `Genes`. `python analysis/54_gene_functions_in_evolved_lines.py` recomputes the published values from that sheet, and rebuilds the assignment from the public COG definitions of NCBI. The rebuilt categories cover all 1,384 genes that have one in the published sheet, with the same category in 99.0%, and lead to the same conclusion: no category differs from expectation.
- From the second, a pilot analysis of published satellite tables took growth temperature, pH and salinity. The notebook later rebuilt all traits from BacDive, GenomeSPOT, the *bacteria-archaea-traits* table and growth-temperature data sets (from the step *Build the species trait table from BacDive, GenomeSPOT, Madin, growth-temperature and predicted growth-rate data*), and only these enter the paper. The traits used are in Supplementary Data 3.

## Data versions
RefSeq release 238, NCBI assembly summary of 27 December 2026, GTDB release 232, KEGG of 27 December 2026, DEG 15, DoriC 14 (12 October 2026), European Nucleotide Archive runs listed in Supplementary Data 11, LTEE-Ecoli v2.0.1 (master branch, 27 December 2026), CRyPTIC release of June 2022 with the table of 17 September 2024, WHO mutation catalogue 2023 (GitHub, 28 December 2026), mtrC-GWAS (GitHub, 28 December 2026), NCBI Pathogen Detection PDG000000032.738, PDG000000036.1875, PDG000000012.2621, PDG000000010.2041 and .2042, PDG000000097.490, PDG000000074.802, PDG000000073.1366 and PDG000000139.231.

## Public data sources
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

The address of every file is given in the notebook or script that downloads it.

## Data that must be obtained from the provider
Files of KEGG, DEG and DoriC, the lists that assign genes to KEGG groups, and the sequences of ISfinder cannot be redistributed here. `src/keggfetch.py` retrieves the KEGG assignments; the KEGG web service is open to academic users. Scripts 19, 20, 37 and 40 use these files for the corresponding results, and `analysis/known_transposons` uses ISfinder.
