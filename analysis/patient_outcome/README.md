# Repeats and patient outcome: steps from public data to the tables

These are the analysis steps behind Supplementary Fig. 31 and Supplementary Data 21, as they were run. `../50_repeats_and_patient_outcome.py` recomputes the published numbers from Supplementary Data 21 and needs none of them. Paths that begin with `/work/outcome/` stand for folders of the original machine; give each part its own folder there. `get.py`, `meta.py` and `sum.py` print or save sample records; later scripts read what earlier ones wrote.

| Folder | Order | What it does |
| --- | --- | --- |
| `h_pylori` | `get.py`, `coh.py`, `dl.py`, `sw.py`, `cag.py`, `oip.py`, `an5.py`; then `phase2.py`, `an4.py` | Diagnosis from the sample record, download, state of *cagA* and *oipA*, odds ratios; the same for eleven other switching genes |
| `h_pylori_adhesins` | `sab.py`, `sabt.py`, `syn.py`, `synt.py` | *sabA* and *sabB* by sequence, then by place in the genome, and odds ratios. Works on the genomes of `h_pylori` |
| `other_species` | `meta.py`, `cls.py`; `nmref.py`, `cjref.py`, `hiref.py`; `nmrun.py`; `nman.py`, `near.py`, `data2.py`, `data3.py` | *N. meningitidis*, *C. jejuni* and *H. influenzae*: sample records, switching genes of the reference genomes, state in every assembly, tests within study and strain family, comparison with closest relatives, final tables. `data3.py` replaces the first meningococcus table of `data2.py`, which compared isolates within countries and mixed disease projects with carriage projects |
| `tuberculosis` | `run.py`, `an.py` | Insertions and deletions in *Rv0678* in the genomes of the published cohort |
| `isolates` | `meta.py`, `sum.py`, `cohort.py`, `asm.py`, `loci.py`, `asmscan2.py` (with `as.c`), `ana2.py`, `scan2.py`, `chk.py` | Repeats in genes against death in five species |
| `metagenomes` | `mg.py`, `refs.py`, `loci.py`, `gut2.py`, `mal2.py` and `run.py` (with `mload2.c`), `dep.py`, `grp.py`, `ibd.py`, `dfu.py` | Repeat lengths in metagenomes of childhood pneumonia, inflammatory bowel disease and foot ulcers |

`lib.py`, `scan2.py` and `nman.py` hold the Mantel–Haenszel and score tests that the other scripts import. The C programs compile with `gcc -O3 -march=native`. The scripts need mappy, NumPy, SciPy and pandas; those that read sequencing runs need fastq-dump of the SRA Toolkit.
