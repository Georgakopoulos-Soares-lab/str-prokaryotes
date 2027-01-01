"""Checks every data file of this repository against data/MANIFEST.tsv: presence, size and SHA-256.

    python data/check_manifest.py            checks the files
    python data/check_manifest.py --write    records the present files; descriptions are kept, those of new files must be added by hand
"""
import csv, hashlib, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]; MANIFEST = ROOT / "data/MANIFEST.tsv"; COLUMNS = ["path", "bytes", "sha256", "format", "description", "source", "used_by"]
FOLDERS = ["data", "example/genomes", "example/expected", "figures/inputs"]
OTHERS = ["figures/FIGURE_NUMBERS.csv", "src/supplementary_data_columns.tsv", "analysis/transport_gene_contractions/loci.tsv", "analysis/transport_gene_contractions/genomes_read.txt", "analysis/rna_processing/library_list.txt"]


def files():
    found = [p for f in FOLDERS for p in (ROOT / f).rglob("*") if p.is_file() and p.suffix not in (".py", ".pyc", ".md") and p.name not in (MANIFEST.name, ".DS_Store")]
    return sorted(p.relative_to(ROOT).as_posix() for p in found + [ROOT / o for o in OTHERS])


def checksum(path):
    with open(ROOT / path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read():
    with open(MANIFEST, encoding="utf-8", newline="") as f:
        return {r["path"]: r for r in csv.DictReader(f, delimiter="\t")}


if __name__ == "__main__":
    old = read() if MANIFEST.exists() else {}
    if "--write" in sys.argv:
        with open(MANIFEST, "w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, COLUMNS, delimiter="\t", lineterminator="\n"); w.writeheader()
            for p in files():
                name = Path(p).name.removesuffix(".gz"); row = {c: old.get(p, {}).get(c, "") for c in COLUMNS}
                w.writerow({**row, "path": p, "bytes": (ROOT / p).stat().st_size, "sha256": checksum(p), "format": name.rsplit(".", 1)[1] + (".gz" if p.endswith(".gz") else "")})
        sys.exit(print(f"{len(files())} files recorded in {MANIFEST.relative_to(ROOT)}"))
    present = set(files()); wrong = [f"missing      {p}" for p in old if p not in present] + [f"not recorded {p}" for p in sorted(present - set(old))]
    wrong += [f"changed      {p}" for p, r in old.items() if p in present and (int(r["bytes"]) != (ROOT / p).stat().st_size or r["sha256"] != checksum(p))]
    print("\n".join(wrong) or f"all {len(old)} data files agree with the manifest"); sys.exit(bool(wrong))
