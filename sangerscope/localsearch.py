"""Identify the organism of a read on this computer, without the NCBI BLAST queue.

NCBI publishes the curated reference sequences of its 16S rRNA (bacteria and
archaea, type strains), ITS and 28S rRNA (fungi) collections and its RefSeq
viral genomes as plain FASTA files: the same sequences as the BLAST databases
"16S_ribosomal_RNA", "ITS_RefSeq_Fungi", "28S_fungal_sequences" and
"ref_viruses_rep_genomes". Each is downloaded once from NCBI's file server
and kept in the SangerScope folder of the user; after that a search takes a
few seconds (about half a minute for viruses), works offline and sends
nothing anywhere.

The search works like BLAST in two steps: every reference sequence is scored
by the number of 12-base words it shares with the read (both strands), and the
best candidates are then aligned to the read (local alignment, megablast-like
scores) to give the percent identity and the part of the read covered.
"""

from __future__ import annotations

import datetime
import gzip
import json
import os
import re
import urllib.error
import urllib.request
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .identify import BlastError, Hit, Identification, interpret

FTP = "https://ftp.ncbi.nlm.nih.gov/refseq/"
# collection -> (description, files on NCBI's server)
COLLECTIONS = {
    "16s": ("NCBI RefSeq 16S rRNA, bacteria and archaea (type strains)",
            ["TargetedLoci/Bacteria/bacteria.16SrRNA.fna.gz", "TargetedLoci/Archaea/archaea.16SrRNA.fna.gz"]),
    "its": ("NCBI RefSeq ITS, fungi", ["TargetedLoci/Fungi/fungi.ITS.fna.gz"]),
    "lsu": ("NCBI RefSeq 28S rRNA (LSU, D1/D2), fungi", ["TargetedLoci/Fungi/fungi.28SrRNA.fna.gz"]),
    "viral": ("NCBI RefSeq viral genomes", ["release/viral/viral.1.1.genomic.fna.gz"]),
}
SIZES = {"16s": "8 MB", "its": "3 MB", "lsu": "2 MB", "viral": "180 MB, about 600 MB on disk"}
K = 12
CANDIDATES = 60
CACHE_VERSION = 2

_ENCODE = np.full(256, 4, dtype=np.uint8)
for _i, _b in enumerate(b"ACGT"):
    _ENCODE[_b] = _i
    _ENCODE[_b + 32] = _i  # lower case


def data_dir() -> Path:
    """$SANGERSCOPE_HOME/identify or ~/.sangerscope/identify."""
    home = os.environ.get("SANGERSCOPE_HOME")
    return (Path(home) if home else Path.home() / ".sangerscope") / "identify"


def _paths(collection: str) -> tuple[Path, Path, Path]:
    base = f"{collection}.v{CACHE_VERSION}"
    folder = data_dir()
    return folder / f"{base}.codes", folder / f"{base}.index.npz", folder / f"{base}.json"


@dataclass
class Collection:
    names: list[str]       # FASTA titles without the accession
    accessions: list[str]
    codes: np.ndarray      # all sequences, 0-3 for ACGT, 4 for anything else, one 4 between sequences
    starts: np.ndarray     # start of every sequence in codes
    lengths: np.ndarray

    def sequence(self, index: int) -> np.ndarray:
        return self.codes[self.starts[index] : self.starts[index] + self.lengths[index]]


def is_downloaded(collection: str) -> bool:
    return all(p.exists() for p in _paths(collection))


def info(collection: str) -> dict:
    """{'description', 'downloaded' (YYYY-MM-DD), 'sequences'} of a downloaded collection, or {}."""
    path = _paths(collection)[2]
    try:
        return json.loads(path.read_text())
    except (OSError, ValueError):
        return {}


def info_text(collection: str) -> str:
    details = info(collection)
    if not details:
        return COLLECTIONS[collection][0]
    return (f"{details.get('description', COLLECTIONS[collection][0])}, {details.get('sequences', 0):,} sequences, "
            f"downloaded {details.get('downloaded', '?')}")


class _Writer:
    """Writes encoded sequences to the codes file as they are read."""

    def __init__(self, path: Path):
        self.handle = path.open("wb")
        self.position = 0
        self.titles: list[str] = []
        self.starts: list[int] = []
        self.lengths: list[int] = []

    def add(self, title: str, sequence: bytes) -> None:
        if self.titles:
            self.handle.write(b"\x04")
            self.position += 1
        codes = _ENCODE[np.frombuffer(sequence, dtype=np.uint8)]
        self.titles.append(title)
        self.starts.append(self.position)
        self.lengths.append(len(codes))
        self.handle.write(codes.tobytes())
        self.position += len(codes)

    def close(self) -> None:
        self.handle.close()


def _release(collection: str) -> None:
    """Close the open copy of a collection, so that its files can be replaced (needed on Windows)."""
    import gc

    if _cache.pop(collection, None) is not None:
        gc.collect()


def _finish(collection: str, writer: _Writer) -> None:
    writer.close()
    _release(collection)
    codes, index, details = _paths(collection)
    partial = data_dir() / f"{collection}.part.npz"
    np.savez_compressed(partial, starts=np.array(writer.starts, dtype=np.int64),
                        lengths=np.array(writer.lengths, dtype=np.int64), titles=np.array(writer.titles, dtype=str))
    partial.replace(index)
    (codes.parent / (codes.name + ".part")).replace(codes)
    details.write_text(json.dumps({"description": COLLECTIONS.get(collection, (collection,))[0],
                                   "downloaded": datetime.date.today().isoformat(),
                                   "sequences": len(writer.titles)}))


def download(collection: str, progress=None) -> None:
    """Fetch the FASTA files from NCBI (again, if already there) and store them in a compact form.

    `progress(fraction)` is called while downloading. Reads the files as they arrive, so that even the viral
    genomes (about 600 million bases) need little memory."""
    folder = data_dir()
    folder.mkdir(parents=True, exist_ok=True)
    codes_path = _paths(collection)[0]
    writer = _Writer(codes_path.parent / (codes_path.name + ".part"))
    files = COLLECTIONS[collection][1]
    reported = -1
    try:
        for number, path in enumerate(files):
            request = urllib.request.Request(FTP + path, headers={"User-Agent": "sangerscope"})
            with urllib.request.urlopen(request, timeout=300) as response:
                total = int(response.headers.get("Content-Length") or 0)
                counter = _Counting(response)
                title, chunks = None, []
                for line in gzip.GzipFile(fileobj=counter):
                    if line.startswith(b">"):
                        if title is not None:
                            writer.add(title, b"".join(chunks))
                        title, chunks = line[1:].strip().decode("utf-8", errors="replace"), []
                        if progress and total:
                            done = int(100 * (number + min(1.0, counter.read_bytes / total)) / len(files))
                            if done != reported:
                                reported = done
                                progress(done / 100)
                    else:
                        chunks.append(line.strip())
                if title is not None:
                    writer.add(title, b"".join(chunks))
    except (urllib.error.URLError, TimeoutError, OSError, EOFError) as ex:
        writer.close()
        raise BlastError("The reference sequences could not be downloaded from NCBI. "
                         "Check the internet connection and try again.") from ex
    _finish(collection, writer)


class _Counting:
    """File-like wrapper that counts the bytes read (for the download progress)."""

    def __init__(self, raw):
        self.raw = raw
        self.read_bytes = 0

    def read(self, size=-1):
        data = self.raw.read(size)
        self.read_bytes += len(data)
        return data


def build(collection: str, titles: list[str], sequences: list[bytes]) -> None:
    """Store a collection of reference sequences in the compact form that search() reads."""
    folder = data_dir()
    folder.mkdir(parents=True, exist_ok=True)
    writer = _Writer(_paths(collection)[0].parent / (_paths(collection)[0].name + ".part"))
    for title, sequence in zip(titles, sequences):
        writer.add(title, sequence)
    _finish(collection, writer)


_cache: dict[str, Collection] = {}


def load(collection: str) -> Collection:
    if collection not in _cache:
        codes_path, index_path, _ = _paths(collection)
        with np.load(index_path) as data:
            titles = [str(t) for t in data["titles"]]
            starts, lengths = data["starts"], data["lengths"]
        accessions, names = zip(*(t.split(" ", 1) if " " in t else (t, t) for t in titles))
        codes = np.memmap(codes_path, dtype=np.uint8, mode="r")
        _cache[collection] = Collection(list(names), list(accessions), codes, starts, lengths)
    return _cache[collection]


def species_of(title: str, viral: bool = False) -> str:
    """'Escherichia coli strain U 5/41 16S ribosomal RNA, complete sequence' -> 'Escherichia coli'.

    Virus names are kept whole up to the isolate or segment ('Severe acute respiratory syndrome coronavirus 2')."""
    title = re.sub(r"^(?:UNVERIFIED|TPA|TPA_asm|TPA_inf|TPA_exp):\s*", "", title)
    if viral or re.search(r"virus|phage|viroid|satellite", title.split(",")[0], re.IGNORECASE):
        name = re.split(r",| \(| isolate | strain | segment | clone | genomic | complete | partial | genome$| DNA | RNA ",
                        title)[0]
        return name.strip()
    words = re.split(r" (?:16S ribosomal|ITS region|internal transcribed|small subunit|large subunit|28S)",
                     title)[0].split()
    count = 3 if words and words[0] in ("Candidatus", "uncultured", "unclassified") else 2
    return " ".join(words[:count])


def _kmers(codes: np.ndarray) -> np.ndarray:
    """12-base word codes at every position; -1 where the word holds anything but ACGT."""
    n = len(codes) - K + 1
    if n <= 0:
        return np.empty(0, dtype=np.int32)
    codes = np.asarray(codes)
    words = np.zeros(n, dtype=np.int32)
    bad = np.zeros(n, dtype=bool)
    for j in range(K):
        part = codes[j : j + n]
        bad |= part > 3
        words <<= 2
        words |= part & 3
    words[bad] = -1
    return words


def _reverse_complement(codes: np.ndarray) -> np.ndarray:
    out = codes[::-1].copy()
    known = out < 4
    out[known] = 3 - out[known]
    return out


def _candidates(db: Collection, query: np.ndarray) -> tuple[list[tuple[int, bool]], np.ndarray]:
    """(sequence index, read is reverse-complemented) of the references sharing the most words with the read,
    and the table of the read's words (1 forward strand, 2 reverse strand)."""
    table = np.zeros(4 ** K, dtype=np.uint8)
    forward = _kmers(query)
    reverse = _kmers(_reverse_complement(query))
    table[forward[forward >= 0]] |= 1
    table[reverse[reverse >= 0]] |= 2
    n_seq = len(db.starts)
    fwd_count = np.zeros(n_seq, dtype=np.int64)
    rev_count = np.zeros(n_seq, dtype=np.int64)
    chunk = 4_000_000
    total = len(db.codes)
    for begin in range(0, total, chunk):
        end = min(total, begin + chunk + K - 1)
        words = _kmers(db.codes[begin:end])
        flags = np.zeros(len(words), dtype=np.uint8)
        ok = words >= 0
        flags[ok] = table[words[ok]]
        hit = np.nonzero(flags)[0]
        if not len(hit):
            continue
        owners = np.searchsorted(db.starts, hit + begin, side="right") - 1
        np.add.at(fwd_count, owners[(flags[hit] & 1) > 0], 1)
        np.add.at(rev_count, owners[(flags[hit] & 2) > 0], 1)
    best = np.maximum(fwd_count, rev_count)
    order = np.argsort(-best)[:CANDIDATES]
    return [(int(i), bool(rev_count[i] > fwd_count[i])) for i in order if best[i] > 0], table


def _window(table: np.ndarray, target: np.ndarray, length: int, reverse: bool) -> tuple[int, int]:
    """Part of a long reference (a viral genome) around the words it shares with the read."""
    words = _kmers(target)
    flag = 2 if reverse else 1
    ok = words >= 0
    positions = np.nonzero(ok & ((table[np.where(ok, words, 0)] & flag) > 0))[0]
    if not len(positions):
        return 0, len(target)
    centre = int(np.median(positions))
    return max(0, centre - length - 200), min(len(target), centre + length + 200)


def _aligner():
    from Bio.Align import PairwiseAligner

    aligner = PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score = 2
    aligner.mismatch_score = -3
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -2
    return aligner


def _align(aligner, query: str, target: str) -> tuple[float, int, int, int, float, str]:
    """identity %, alignment length, first and last query base, score of the best local alignment.

    Positions where the reference has an ambiguous base (N or another IUPAC code) are left out of the identity."""
    alignment = aligner.align(target, query)[0]
    target_blocks, query_blocks = alignment.aligned
    matches = uncertain = 0
    for (t0, t1), (q0, q1) in zip(target_blocks, query_blocks):
        pairs = list(zip(target[t0:t1], query[q0:q1]))
        matches += sum(a == b != "N" for a, b in pairs)
        uncertain += sum(a == "N" for a, _ in pairs)  # ambiguous base in the reference: says nothing about the read
    length = -uncertain
    previous = None
    for (t0, t1), (q0, q1) in zip(target_blocks, query_blocks):
        if previous:
            length += max(t0 - previous[0], q0 - previous[1])
        length += t1 - t0
        previous = (t1, q1)
    first, last = int(query_blocks[0][0]) + 1, int(query_blocks[-1][1])
    segment = target[int(target_blocks[0][0]) : int(target_blocks[-1][1])]
    return 100.0 * matches / max(length, 1), length, first, last, float(alignment.score), segment


def search(sequence: str, collection: str, database_name: str, progress=None) -> Identification:
    if len(sequence) < 50:
        raise BlastError("The sequence is too short to identify (fewer than 50 bases after trimming).")
    if not is_downloaded(collection):
        download(collection, progress)
    db = load(collection)
    query = _ENCODE[np.frombuffer(sequence.encode(), dtype=np.uint8)]
    aligner = _aligner()
    reverse_text = "".join("ACGTN"[c] for c in _reverse_complement(query))
    forward_text = "".join("ACGTN"[c] for c in query)
    hits = []
    candidates, table = _candidates(db, query)
    for index, reverse in candidates:
        codes = np.asarray(db.sequence(index))
        if len(codes) > 4 * len(query) + 400:
            first, last = _window(table, codes, len(query), reverse)
            codes = codes[first:last]
        target = "".join("ACGTN"[c] for c in codes)
        read = reverse_text if reverse else forward_text
        identity, length, first, last, score, segment = _align(aligner, read, target)
        title = db.names[index]
        hits.append(Hit(species=species_of(title, collection == "viral"), title=title, accession=db.accessions[index], identity=identity,
                        coverage=100.0 * (last - first + 1) / len(read), evalue=0.0, bit_score=score, aligned=length,
                        segment=segment if not reverse else segment.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]))
    hits.sort(key=lambda h: (-h.bit_score, -h.identity))
    result = Identification("", database_name, len(sequence), hits[:25])
    result.database_info = info_text(collection)
    interpret(result)
    return result
