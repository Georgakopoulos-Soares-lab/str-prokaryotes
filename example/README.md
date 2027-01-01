# Example: from genome sequence to STR loci

```
make example
```
or, from the main folder after `make`, `python example/run_example.py [output folder]`.

## Input
`genomes` contains the sequence (`.fna.gz`) and annotation (`.gff.gz`) of three complete genomes, as downloaded from NCBI RefSeq.

| Assembly | Genome |
| --- | --- |
| GCF_000008805.1 | *Neisseria meningitidis* MC58, in which changes in repeat length switch surface proteins on and off |
| GCF_000027325.1 | *Mycoplasmoides genitalium* G37, with fewer STRs than expected by chance |
| GCF_000186245.1 | *Nitratifractor salsuginis* DSM 16511, with an exceptionally large number of STR loci |

## Steps
1. The counter used for the complete genomes of the study (`src/strscan.c`) finds every perfect tandem repeat with units of 1-9 bp, at least three copies and at least 10 bp.
2. The same counter is applied to a simulated sequence of the same length and dinucleotide frequencies, which gives the number expected at random.
3. Repeats with units of 5-9 bp and at least four copies are STR loci. Each is assigned to the protein-coding gene that contains it, or to the nearest one.
4. The counts are compared with Supplementary Data 1, and both tables with those in `expected`. The program stops with an error if they differ.

## Output
Both tables are tab-separated and written to `output`.

| `summary.tsv` | |
| --- | --- |
| `assembly`, `species`, `bp` | Genome and its length |
| `STRs`, `STRs_published` | STRs counted here and in Supplementary Data 1 |
| `STRs_expected_at_random`, `ratio` | Number in simulated sequence, and observed over expected |
| `STR_loci`, `STR_loci_published` | STR loci counted here and in Supplementary Data 1 |
| `loci_in_genes`, `loci_that_shift_a_reading_frame` | Loci within a gene, and those among them whose unit is not a multiple of three bases |

| `str_loci.tsv` | |
| --- | --- |
| `assembly`, `sequence`, `start`, `end` | Position of the locus, counted from 1 |
| `unit`, `unit_bp`, `copies` | Repeated unit on the forward strand, its length and the number of complete copies |
| `location` | Within a gene, across the edge of a gene, or between genes |
| `nearest_gene`, `product`, `distance_bp` | Gene that contains the locus or lies nearest to it |
| `change_shifts_reading_frame` | Whether a gain or loss of one copy shifts the reading frame of the gene |
