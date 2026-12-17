"""Rebuild sangerscope/assets/reference_index.txt.gz after the reference/ folder changes.

Run from the repository root after committing the new reference files:
    python packaging/make_reference_index.py
then commit the index. The index records the commit the sequences are downloaded from.
"""
import gzip
import pathlib
import subprocess

root = pathlib.Path(__file__).resolve().parent.parent
commit = subprocess.check_output(["git", "log", "-1", "--format=%H", "--", "reference"], cwd=root, text=True).strip()
names = sorted(p.name[:-6] for p in (root / "reference").iterdir() if p.name.endswith(".fasta"))
text = f"# commit {commit}\n" + "\n".join(names) + "\n"
with gzip.GzipFile(root / "sangerscope" / "assets" / "reference_index.txt.gz", "wb", mtime=0) as out:
    out.write(text.encode())
print(f"{len(names)} references, commit {commit}")
