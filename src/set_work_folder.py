"""Copy the analysis scripts with the folders of the original machine replaced by one of yours.

    python src/set_work_folder.py /data/str_work my_analysis

The step-by-step records (for example analysis/insertion_mobility, known_transposons, patient_outcome) keep
the paths they were run with, such as /work/mobility. In the copy, /work/mobility becomes
/data/str_work/work/mobility, and so on. The originals are not changed. The printed list names the folders
that the scripts expect; put the downloaded inputs there before running a step.
"""
import re, shutil, sys
from pathlib import Path

OLD = re.compile(r"(?<![\w.~/-])/(work|home/claude|root|mnt/user-data)(?=/)")


def main(folder, copy):
    source = Path(__file__).resolve().parents[1] / "analysis"
    folder, copy = Path(folder).resolve(), Path(copy).resolve()
    if copy.exists():
        sys.exit(f"{copy} exists already; name a new folder")
    if copy.is_relative_to(source):
        sys.exit("choose a folder outside analysis")
    shutil.copytree(source, copy, ignore=shutil.ignore_patterns("__pycache__"))
    used = set()
    for f in sorted(copy.rglob("*")):
        if f.suffix not in (".py", ".sh", ".c", ".md"):
            continue
        text = f.read_text(encoding="utf-8")
        new = OLD.sub(lambda m: f"{folder}/{m[1]}", text)
        if new != text:
            used.update(re.findall(re.escape(str(folder)) + r"/(?:work/\w+|home/claude/\w+|root/\w+|mnt/user-data/\w+)", new))
            f.write_text(new, encoding="utf-8")
            print("changed", f.relative_to(copy))
    print("folders the scripts expect:", *sorted(used), sep="\n  ")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(*sys.argv[1:])
