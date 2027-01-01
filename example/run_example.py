"""Runs the core of the analysis on three small genomes: counts STRs, finds the STR loci, places them in genes and checks the result.

    python example/run_example.py [output folder]

The genomes and their annotation are in example/genomes, as downloaded from NCBI RefSeq. The counter is the one used for the
complete genomes of the paper (src/strscan.c). Tables are written to example/output unless another folder is given, and are
compared with those in example/expected and with the published counts. The program ends with an error if they differ.
"""
import gzip, sys
from pathlib import Path
import numpy as np, pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "src"))
try:
    import scanlib
except OSError:
    sys.exit("The counter is not compiled yet. Run 'make' in the main folder first.")
# accession: species, STRs and STR loci in Supplementary Data 1
PUBLISHED = {"GCF_000008805.1": ("Neisseria meningitidis", 832, 11), "GCF_000027325.1": ("Mycoplasmoides genitalium", 116, 1), "GCF_000186245.1": ("Nitratifractor salsuginis", 615, 81)}


def sequences(text):
    """one sequence per FASTA record, by name"""
    return {r.split(None, 1)[0]: r.partition("\n")[2].replace("\n", "").upper() for r in text.split(">")[1:]}


def genes(path):
    """protein-coding sequences of a GFF file: sequence, start and end (1-based, inclusive), strand, gene, product"""
    rows = []
    with gzip.open(path, "rt") as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) == 9 and c[2] == "CDS":
                a = dict(x.split("=", 1) for x in c[8].split(";") if "=" in x)
                rows.append((c[0], int(c[3]), int(c[4]), c[6], a.get("gene", a.get("locus_tag", "")), a.get("product", "").replace("%2C", ",").replace("%3B", ";")))
    return pd.DataFrame(rows, columns="sequence start end strand gene product".split())


def analyse(accession):
    fasta = gzip.open(next(HERE.glob(f"genomes/{accession}_*.fna.gz"))).read()
    records, _, tracts = scanlib.scan(fasta, seed=1, sim=1)       # counts, and counts in simulated sequence with the same dinucleotide frequencies
    seq = sequences(fasta.decode()); names = list(seq); cds = genes(next(HERE.glob(f"genomes/{accession}_*.gff.gz")))
    loci = tracts[(tracts["k"] >= 5) & (tracts["len"] >= 4 * tracts["k"].astype(int))]        # STR locus: unit of 5-9 bp, at least four copies
    rows = []
    for t in np.sort(loci, order=["rec", "start"]):
        name, start, end, k = names[t["rec"]], int(t["start"]) + 1, int(t["start"]) + int(t["len"]), int(t["k"])
        g = cds[cds.sequence == name]; inside = g[(g.start <= start) & (g.end >= end)]
        gap = np.maximum(g.start - end, start - g.end).clip(lower=0); near = inside.iloc[0] if len(inside) else g.loc[gap.idxmin()]
        rows.append((accession, name, start, end, seq[name][start - 1:start - 1 + k], k, int(t["len"]) // k, "gene" if len(inside) else "between genes" if gap.min() else "edge of a gene",
                     near.gene, near["product"], 0 if len(inside) else int(gap.min()), "yes" if len(inside) and k % 3 else "no"))
    loci = pd.DataFrame(rows, columns="assembly sequence start end unit unit_bp copies location nearest_gene product distance_bp change_shifts_reading_frame".split())
    species, strs, n = PUBLISHED[accession]; found, expected = int(records["n"].sum()), int(records["sn"].sum())
    return loci, (accession, species, int(records["len"].sum()), found, strs, expected, round(found / expected, 2), len(loci), n, int((loci.location == "gene").sum()), int((loci.change_shifts_reading_frame == "yes").sum()))


def main(out):
    out.mkdir(parents=True, exist_ok=True); tables, rows = zip(*map(analyse, PUBLISHED))
    summary = pd.DataFrame(rows, columns="assembly species bp STRs STRs_published STRs_expected_at_random ratio STR_loci STR_loci_published loci_in_genes loci_that_shift_a_reading_frame".split())
    summary.to_csv(out / "summary.tsv", sep="\t", index=False); pd.concat(tables).to_csv(out / "str_loci.tsv", sep="\t", index=False)
    print(summary.drop(columns="assembly").astype(object).set_index("species").T.to_string(), f"\n\nTables written to {out}")
    wrong = []
    if (summary.STRs != summary.STRs_published).any() or (summary.STR_loci != summary.STR_loci_published).any(): wrong.append("the counts differ from Supplementary Data 1")
    want = pd.read_csv(HERE / "expected/summary.tsv", sep="\t"); random = ["STRs_expected_at_random", "ratio"]
    got = pd.read_csv(out / "summary.tsv", sep="\t")
    if not got.drop(columns=random).equals(want.drop(columns=random)) or (got[random] / want[random] - 1).abs().max().max() > .05: wrong.append("summary.tsv differs from the expected table")
    if (out / "str_loci.tsv").read_text() != (HERE / "expected/str_loci.tsv").read_text(): wrong.append("str_loci.tsv differs from the expected table")
    if wrong: sys.exit("FAILED: " + "; ".join(wrong))
    print("The counts agree with Supplementary Data 1, and both tables with example/expected.")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "output")
