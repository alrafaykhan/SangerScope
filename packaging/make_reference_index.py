"""Rebuild sangerscope/assets/reference_index.txt.gz after the reference/ folder changes.

Run from the repository root after committing the new reference files:
    python packaging/make_reference_index.py
then commit the index. The index records the commit the sequences are downloaded from and a fingerprint of each file.
"""
import gzip
import hashlib
import pathlib
import subprocess

root = pathlib.Path(__file__).resolve().parent.parent
commit = subprocess.check_output(["git", "log", "-1", "--format=%H", "--", "reference"], cwd=root, text=True).strip()
files = sorted((p for p in (root / "reference").iterdir() if p.name.endswith(".fasta")), key=lambda p: p.name)
names = [p.name[:-6] for p in files]
# each name with a fingerprint (SHA-256, first 16 hex digits) of the file, checked after every download
lines = [f"{p.name[:-6]}\t{hashlib.sha256(p.read_bytes()).hexdigest()[:16]}" for p in files]
text = f"# commit {commit}\n" + "\n".join(lines) + "\n"
with gzip.GzipFile(root / "sangerscope" / "assets" / "reference_index.txt.gz", "wb", mtime=0) as out:
    out.write(text.encode())
print(f"{len(names)} references, commit {commit}")
