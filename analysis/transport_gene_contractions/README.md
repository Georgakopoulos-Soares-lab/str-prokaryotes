# Contractions in *mexB* and *pirA*: broken genes, patients and sputum

These are the steps behind Supplementary Fig. 37 and Supplementary Data 26, as they were run. Run them in one work folder, in this order.

| Script | What it does |
| --- | --- |
| `load.py` | Reads the repeat lengths, sources and closest relatives of 10,993 genomes from the package; the other scripts import it |
| `scan.py accessions.txt workers` | Downloads assemblies from NCBI, aligns the genes of PAO1 and records the state of each gene in `st/` |
| `isolate_metadata.py metadata.tsv` | Adds strain names and dates from the NCBI Pathogen Detection table |
| `patients.py`, `repeats_within_patients.py`, `timing.py`, `patient_tables.py` | Isolates of one patient, repeats with two lengths in a patient, order of the lengths, tables |
| `broken.py`, `broken_genes.py` | Putative independent origins of broken genes, ranked by their excess in chronic lung infection |
| `sputum_metadata.py`, `sputum_reads.py probe 8`, `select_sputum.py`, `sputum_reads.py full 8 spt/full.txt` | Finds public sputum runs, screens each with 80 million bases, and reads those with enough *P. aeruginosa* |
| `sputum_summary.py`, `sputum_patients.py`, `figure_inputs.py` | Contracted reads by sample and patient, and the tables of the figure |

Set `PACKAGE` (the folder `STR_prokaryotes_data`, with `7_Intermediate_files` complete; see `docs/WORKING_FILES.md`), `MINIMAP2`, `FASTQ_DUMP` (SRA Toolkit), `READLOCI` (`make others` builds it) and `OUT_INPUTS` (folder for the tables). The work folder must hold `pao1_cds_from_genomic.fna` (NC_002516.2), `sra_pseudomonas.pkl` (sample records of the runs in Supplementary Data 20), `lab/loci.tsv` (the 2,181 repeats with their flanks) and the folder `res`. This folder holds `loci.tsv` and `genomes_read.txt`, the accessions of the genomes read.
