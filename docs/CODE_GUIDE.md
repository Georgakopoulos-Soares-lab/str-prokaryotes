# Guide to the code

This guide lists the script behind each result of the paper and describes the programs in `src`. [WORKING_FILES.md](WORKING_FILES.md) explains how to rerun the analysis from public data.

## Where each result comes from
Every figure is drawn by the script of the same number in `figures/scripts`. The analysis behind it is in:

| Result | Code |
| --- | --- |
| Fig. 1a-c, Supplementary Figs. 1-3, 4b, 5 and 6 | `notebook`, `analysis/27_final_figures_and_tables.py` |
| Fig. 1d,e | `analysis/41_traits_all_species.py` |
| Supplementary Fig. 7 | `analysis/12_case_studies.py`, `14_classes_between_species.py` |
| Fig. 2a-c, Supplementary Figs. 4a, 11a,b, 14, 15b and 16b, Supplementary Data 18 | `analysis/37_gene_screen_all_species.py` with `src/genescreen.py` |
| Fig. 2d-f, Supplementary Fig. 17, Supplementary Data 18 | `analysis/38_read_repeats.py`, `39_recent_changes.py`, `40_genes_that_gain_and_lose_units.py` |
| Supplementary Figs. 8-10, 11c, 12 and 13 | `notebook` |
| Earlier separate screens (Supplementary Data 7, 9 and 12) | `analysis/11_presence_screens.py`, `28_repair_uptake_pathways.py`, `17_pathways_origin.py`, `19_kegg_restriction.py` |
| Fig. 3, Supplementary Figs. 18-20 | `analysis/22_tigr02436_finished_genomes.py`, `23_tigr02436_human_body.py`, `24_families_that_mark_insertions.py`, `26_gut_raw_reads.py` |
| Fig. 4, Supplementary Fig. 21 | `analysis/29_core_and_accessory_genes.py` |
| Share of accessory families against STR locus abundance | `analysis/33_recurrent_repeats_and_open_genomes.py` |
| Fig. 5a-c, Supplementary Fig. 25 | `analysis/12_case_studies.py`, `15_figures_7_8.py`, `21_raw_reads.py` |
| Fig. 5d,e | `analysis/25_repeats_in_protein_structures.py` |
| Supplementary Figs. 15a,c,d and 16a | `analysis/17_pathways_origin.py`, `19_kegg_restriction.py`, `20_essential_origins.py` |
| Supplementary Figs. 22-24 | `analysis/10_gene_classes.py`, `13_origin_terminus.py`, `17_pathways_origin.py`, `19_kegg_restriction.py` |
| Fig. 6, Supplementary Fig. 26, Supplementary Data 15 | `analysis/31_repeats_and_drug_resistance.py` |
| Fig. 7a-d, Supplementary Fig. 27 | `analysis/32_repeat_contractions_in_two_infections.py` |
| Fig. 7e,f, Supplementary Fig. 28 | `analysis/33_recurrent_repeats_and_open_genomes.py`, `32_repeat_contractions_in_two_infections.py` |
| Opening of the porin (Fig. 8a) | `figures/render_structures.py pore_copies`, then `analysis/36_porin_opening.py` |
| Fig. 8b,c, Supplementary Table 5, Supplementary Data 19 | `analysis/42_read_ompk35.py` reads both porins in 2,186 public assemblies; `43_ompk35_and_resistance.py` makes the tests |
| Fig. 8d-f, Supplementary Fig. 29, Supplementary Data 17 | `analysis/35_further_pathogens_results.py`; genomes chosen and read by `34_further_pathogens.py` with `src/healthscan.py`; raw reads by `src/readconfirm.py` |
| Supplementary Fig. 30, Supplementary Data 20 | `analysis/44_raw_reads_of_lineages.py` checks one isolate per lineage in its raw reads; `45_porins_in_isolates_with_only_reads.py` and `46_pseudomonas_isolates_with_only_reads.py` read isolates that have no assembly, with `src/sra.py` and `src/readloci.c`; `47_pseudomonas_replication.py` and `49_results_from_reads.py` make the tests and tables |
| Supplementary Fig. 31, Supplementary Data 21 | `analysis/50_repeats_and_patient_outcome.py` recomputes the odds ratios from the workbook; `analysis/patient_outcome` holds the steps from public genomes and metagenomes to the tables, with its own README |
| Supplementary Figs. 32-34, Supplementary Data 22 | `analysis/insertion_mobility` holds the steps from public genomes and structures to the tables, with its own README |
| Supplementary Fig. 35, Supplementary Data 23 | `analysis/rna_processing` holds the steps from public RNA sequencing runs to the tables, with its own README |
| Mismatch repair and gene functions in evolved *E. coli* (Supplementary Data 13) | `analysis/52_mismatch_repair_permutation_test.py`, `54_gene_functions_in_evolved_lines.py` |
| Shuffled control for reading frames (Fig. 5a, Supplementary Data 11) | `analysis/53_reading_frame_control.py` |
| Supplementary Fig. 39, Supplementary Data 28 | `analysis/str_loci_origin` compares STR loci near TIGR02436 with those elsewhere and with other genomes of the same genera, with its own README |
| Supplementary Fig. 38, Supplementary Data 27 | `analysis/known_transposons` holds the steps from genomes and ISfinder to the tables, with its own README |
| Supplementary Fig. 37, Supplementary Data 26 | `analysis/transport_gene_contractions` holds the steps from public genomes, sample records and sputum sequencing runs to the tables, with its own README |
| Supplementary Fig. 36, Supplementary Data 24 | `analysis/insertion_polymorphism` holds the steps from public assemblies and sequencing runs to the tables, with its own README |
| Layout and column explanations of the Supplementary Data workbooks | `analysis/48_format_supplementary_data.py` with `src/supplementary_data_columns.tsv` |
| Supplementary Data, Source Data | `analysis/16_supplementary_and_source_data.py`, `18_final_tables_and_word_files.py`, `27_final_figures_and_tables.py`, `30_final_numbering_and_tables.py` |

## Programs in src
| File | Task |
| --- | --- |
| `strscan.c`, `scanlib.py`, `bulk.py` | Count STRs in complete genomes, with a simulated expectation, and save the position and flanks of each tract |
| `agg.c`, `agglib.py`, `refseq_all.py`, `gtdb_reps.py` | Count STRs per assembly in RefSeq drafts and GTDB representatives, with a closed-form expectation |
| `gff.py`, `gff_draft.py`, `fna.py`, `fetch.py`, `window.py` | Download annotation, sequences and proteins; `window.py` keeps base counts in 5 kb windows |
| `gffparse.py`, `genes2.py`, `build.py`, `genecls.py` | Parse annotation, assign repeats to genes, sort genes into 22 classes |
| `pic.c`, `strlib.py` | Phylogenetic regression by independent contrasts, with errors robust to clade |
| `genescreen.py`, `randomsets.c` | Phylogenetic mixed model for gene families, single genes and groups of genes, with the gene content of each species as random effect |
| `cases.py`, `caselib.py` | Case studies: protein clusters, tract matching, gene state, ancestry and mixed models |
| `pathways.py` | Sort Gene Ontology processes into 43 pathways by name |
| `keggfetch.py` | Download KEGG gene assignments and the matching RefSeq annotation |
| `readcheck.py`, `readscan.c` | Count repeat-tract lengths in raw reads between exact flanks |
| `loci_mod.py`, `hairpin.c`, `empty_site.c` | Sequence around TIGR02436 genes and controls, pairing of the two sides, and alignment with the empty site |
| `hbmod.py`, `arrays.c` | Find TIGR02436 in MGnify genomes and assembled metagenomes, and count STR loci |
| `famloci.py`, `hpscreen.py`, `hpscreen.c`, `hypscreen.py` | Hairpin arms and STR loci around every gene of 2,918 genomes, and clusters of unnamed proteins |
| `ingene.py`, `pfamscan.py` | STR loci inside genes, and Pfam domains of unnamed proteins |
| `afdb.py`, `afrep.py`, `ribbon.py` | Fetch AlphaFold proteomes, map repeats on them and draw structures |
| `gutreads.py`, `gutreads2.py`, `readscan15.c` | Distances between flanks in raw reads of gut samples |
| `accessory.py`, `accessory2.py` | Protein clusters, core and accessory genes and their repeats in twelve species |
| `cryptic.py`, `whocat.py`, `kin.py` | Variant calls of the CRyPTIC isolates, tables of the WHO mutation catalogue, and decomposition of the kinship matrix |
| `clinscan.py`, `clinscan.c` | Length of every reference repeat and a 31-mer sketch in downloaded assemblies |
| `healthscan.py` | As `clinscan.py`, for the six further pathogens: appends each genome to one file, and can keep matches to a pattern (loop 3 of *ompK36*) |
| `readconfirm.py` | Counts the length of one repeat in raw Illumina reads, one isolate per lineage |
| `oriter.py` | Origin and terminus from GC skew, and position along the chromosome |
| `natfig.py` | Shared figure style |

## Conventions
- **Complete programs.** Script 33 and scripts 35 to 54 run on their own; each starts with a description of its arguments, input and output.
- **Analysis steps.** Scripts 10 to 32 and 34, and the folders in `analysis`, document the analysis as it was carried out. Scripts 10 to 30 share variables and run in one Python session after `00_setup.py`.
- **Notebook.** `notebook/STR_analysis_notebook.ipynb` records every step in chronological order with its printed output, including steps that were later corrected. Where the notebook and a numbered script differ, the numbered script gives the final version.
- **Figure numbers.** Scripts 10 to 32 and the corresponding part of the notebook use, in their code, the figure numbers in force when they ran. `figures/FIGURE_NUMBERS.csv` translates them into the numbers of the paper.
- **Terms.** In code and file names, *finished* stands for complete genomes, *array* for STR locus, and *new species* for species represented by draft genomes only.
