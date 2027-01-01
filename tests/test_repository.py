"""Checks that hold for the whole repository: every script compiles, none names a folder of a particular machine, and the data files open without pickle."""
import re, sys, warnings
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / "figures"))
from inputio import load

warnings.simplefilter("ignore", SyntaxWarning)
files = [p for f in ("analysis", "data", "example", "figures", "src", "tests") for p in sorted((ROOT / f).rglob("*"))]
scripts = [p for p in files if p.suffix == ".py"]
machine = re.compile(r"(?<![\w.~/$}-])/(?:work|root|tmp|home|mnt|Users)/\w")
for p in scripts:
    text = p.read_text(encoding="utf-8"); compile(text, str(p), "exec")
    found = machine.search(text); assert not found, f"{p.relative_to(ROOT)} names a fixed folder: {text[found.start():found.start() + 60]!r}"
print(f"{len(scripts)} scripts compile and name no fixed folder")
pickles = [p for p in files if p.suffix in (".pkl", ".pk", ".pickle")]; assert not pickles, pickles
tables = [p for p in sorted((ROOT / "figures/inputs").rglob("*.npz"))]
for p in tables: load(p)
print(f"{len(tables)} figure inputs open without pickle")
