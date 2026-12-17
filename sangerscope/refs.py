"""Locating the built-in human reference sequences.

They are read from a folder of FASTA files or one zip archive when one is present (a source
checkout, the Docker image). Otherwise, as in the Windows installer, only their names are shipped
(assets/reference_index.txt.gz) and each sequence is downloaded the first time it is used, from
the same files in the SangerScope repository, and kept on this computer for later, offline use.
"""

from __future__ import annotations

import gzip
import http.client
import hashlib
import os
import re
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from functools import lru_cache
from pathlib import Path

from .reference import Reference, ReferenceError

ARCHIVE_NAME = "references.zip"
INDEX_PATH = Path(__file__).resolve().parent / "assets" / "reference_index.txt.gz"
RAW_URL = "https://raw.githubusercontent.com/alrafaykhan/SangerScope/{ref}/reference/{name}"
TIMEOUT = 60


@lru_cache(maxsize=1)
def _index_full() -> tuple[str, tuple[str, ...], dict[str, str]]:
    """(commit the sequences are taken from, sorted names, name -> fingerprint) of the downloadable references."""
    if not INDEX_PATH.is_file():
        return "", (), {}
    commit, names, prints = "", [], {}
    for line in gzip.decompress(INDEX_PATH.read_bytes()).decode().splitlines():
        if line.startswith("# commit "):
            commit = line.split()[-1]
        elif line and not line.startswith("#"):
            name, _, fingerprint = line.partition("\t")
            names.append(name)
            if fingerprint:
                prints[name] = fingerprint
    return commit, tuple(sorted(names)), prints


def _index() -> tuple[str, tuple[str, ...]]:
    """(commit the sequences are taken from, sorted names) of the downloadable references."""
    commit, names, _ = _index_full()
    return commit, names


def _genuine(name: str, data: bytes) -> bool:
    """Whether `data` is exactly the published file of `name` (its fingerprint matches the index).

    A network filter or proxy can answer a download with its own page ("access blocked") instead of
    the sequence; such a page, or a damaged copy, must never be used as a reference."""
    expected = _index_full()[2].get(name)
    if expected is None:
        return data.lstrip().startswith(b">")
    return hashlib.sha256(data).hexdigest()[:16] == expected


def cache_dir() -> Path:
    """Where downloaded built-in references are kept: $SANGERSCOPE_HOME/human-references
    or ~/.sangerscope/human-references."""
    home = os.environ.get("SANGERSCOPE_HOME")
    return (Path(home) if home else Path.home() / ".sangerscope") / "human-references"


def is_downloaded(name: str) -> bool:
    return (cache_dir() / f"{name}.fasta").is_file()


def _download(name: str) -> Reference:
    """The built-in reference `name`, from this computer's copy or downloaded once and kept."""
    path = cache_dir() / f"{name}.fasta"
    if path.is_file():
        data = path.read_bytes()
        if _genuine(name, data):
            return Reference.from_bytes(data, f"{name}.fasta")
        path.unlink(missing_ok=True)  # not the published sequence (blocked page, damaged copy): download again
    commit, names = _index()
    if name not in names:
        raise ReferenceError(f"Reference not found: {name}")
    filename = urllib.parse.quote(f"{name}.fasta")
    last: Exception | None = None
    for ref in dict.fromkeys(r for r in (commit, "master") if r):
        request = urllib.request.Request(RAW_URL.format(ref=ref, name=filename), headers={"User-Agent": "sangerscope"})
        try:
            with urllib.request.urlopen(request, timeout=TIMEOUT) as response:
                data = response.read()
            if not _genuine(name, data):
                raise ReferenceError("the network returned something else than the sequence; a firewall or "
                                     "web filter may block raw.githubusercontent.com")
            reference = Reference.from_bytes(data, f"{name}.fasta")
        except (urllib.error.URLError, OSError, ReferenceError, ValueError, http.client.HTTPException) as ex:
            last = ex
            continue
        path.parent.mkdir(parents=True, exist_ok=True)
        part = path.with_name(path.name + ".part")
        part.write_bytes(data)
        os.replace(part, path)
        return reference
    reason = getattr(last, "reason", None) or last
    raise ReferenceError(
        f"Could not download the sequence of {name} ({reason}). Check the internet connection and try again: "
        "each gene is downloaded once, the first time it is used, and then works offline."
    )


def default_reference_dir() -> Path:
    """Where the built-in references are: a folder of .fasta files or a references.zip archive.

    $SANGERSCOPE_REFERENCE_DIR if set, else ./reference or ./references.zip, else the same
    next to the package.
    """
    env = os.environ.get("SANGERSCOPE_REFERENCE_DIR")
    if env:
        return Path(env)
    for base in (Path.cwd(), Path(__file__).resolve().parent.parent):
        if (base / "reference").is_dir():
            return base / "reference"
        if (base / ARCHIVE_NAME).is_file():
            return base / ARCHIVE_NAME
    return Path.cwd() / "reference"


def _local(source: Path) -> bool:
    return source.is_dir() or (source.is_file() and zipfile.is_zipfile(source))


def downloads_on_demand(source: str | Path) -> bool:
    """True when the built-in sequences are not on this computer but downloaded as they are used."""
    return not _local(Path(source)) and bool(_index()[1])


def list_bundled(source: str | Path) -> list[str]:
    """Names (without .fasta) of the built-in references in a folder or zip archive, sorted."""
    source = Path(source)
    if source.is_dir():
        return sorted(p.name[:-6] for p in source.iterdir() if p.name.endswith(".fasta"))
    if source.is_file() and zipfile.is_zipfile(source):
        with zipfile.ZipFile(source) as archive:
            return sorted(Path(n).name[:-6] for n in archive.namelist() if n.endswith(".fasta"))
    return list(_index()[1])


def load_bundled(source: str | Path, name: str) -> Reference:
    source = Path(source)
    filename = f"{name}.fasta"
    if source.is_dir():
        path = source / filename
        if not path.is_file():
            raise ReferenceError(f"Reference not found: {name}")
        return Reference.from_file(path)
    if source.is_file() and zipfile.is_zipfile(source):
        with zipfile.ZipFile(source) as archive:
            try:
                data = archive.read(filename)
            except KeyError:
                raise ReferenceError(f"Reference not found: {name}") from None
        return Reference.from_bytes(data, filename)
    return _download(name)


@lru_cache(maxsize=1)
def mane_select() -> dict[str, str]:
    """Built-in transcript name -> accession of the gene's MANE Select transcript."""
    path = Path(__file__).resolve().parent / "assets" / "mane_select.tsv"
    table: dict[str, str] = {}
    if path.is_file():
        for line in path.read_text().splitlines():
            if line and not line.startswith("#") and "\t" in line:
                name, accession = line.split("\t", 1)
                table[name] = accession
    return table


def display_name(name: str) -> str:
    """Name with a mark when the transcript is the gene's MANE Select transcript."""
    accession = mane_select().get(name)
    if accession is None:
        return name
    if name.startswith(accession + "("):
        return f"{name}  ★ MANE Select"
    return f"{name}  ★ MANE Select (current version is {accession})"


def search(names: list[str], query: str, limit: int = 50) -> list[str]:
    """Built-in references matching a gene symbol or transcript accession (case-insensitive).

    Exact gene symbol matches come first (the MANE Select transcript at the top), then symbols
    and accessions starting with the query.
    """
    q = query.strip().upper()
    if not q:
        return []
    mane = mane_select()
    exact, prefix, contains = [], [], []
    for name in names:
        upper = name.upper()
        match = re.match(r"^(.*)\((.*)\)$", upper)
        accession, gene = (match.group(1), match.group(2)) if match else (upper, "")
        if gene == q or upper == q or accession == q or accession.split(".")[0] == q:
            exact.append(name)
        elif gene.startswith(q) or accession.startswith(q):
            prefix.append(name)
        elif q in upper:
            contains.append(name)
    exact.sort(key=lambda n: (n not in mane, n))
    prefix.sort(key=lambda n: (n not in mane, n))
    return (exact + prefix + contains)[:limit]


def resolve(spec: str, reference_dir: Path | None = None) -> Reference:
    """A reference from a file path, a built-in name such as 'NM_000059.3(BRCA2)', a reference saved
    from NCBI, or a gene symbol (its MANE Select transcript, or its only built-in transcript)."""
    path = Path(spec)
    if path.is_file():
        return Reference.from_file(path)
    from .ncbi import user_reference_dir

    saved = user_reference_dir() / f"{spec}.fasta"
    if saved.is_file():
        return Reference.from_file(saved)
    source = reference_dir or default_reference_dir()
    names = list_bundled(source)
    if spec in names:
        return load_bundled(source, spec)
    suffix = f"({spec.upper()})"
    matches = [n for n in names if n.upper().endswith(suffix)]
    if len(matches) == 1:
        return load_bundled(source, matches[0])
    if len(matches) > 1:
        select = [n for n in matches if n in mane_select()]
        if len(select) == 1:
            return load_bundled(source, select[0])
        raise ReferenceError(f"Several transcripts are built in for {spec}; name one of: {', '.join(matches[:8])}")
    raise ReferenceError(f"Reference not found: {spec}")
