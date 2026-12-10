"""Identify the organism of a read on this computer, without the NCBI BLAST queue.

NCBI publishes the curated reference sequences of its 16S rRNA (bacteria and
archaea, type strains) and ITS (fungi) collections as plain FASTA files: the
same sequences as the BLAST databases "16S_ribosomal_RNA" and
"ITS_RefSeq_Fungi". They are downloaded once (about 11 MB) from NCBI's file
server and kept in the SangerScope folder of the user; after that a search
takes a few seconds, works offline and sends nothing anywhere.

The search works like BLAST in two steps: every reference sequence is scored
by the number of 12-base words it shares with the read (both strands), and the
best candidates are then aligned to the read (local alignment, megablast-like
scores) to give the percent identity and the part of the read covered.
"""

from __future__ import annotations

import gzip
import os
import re
import urllib.error
import urllib.request
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .identify import BlastError, Hit, Identification, interpret

FTP = "https://ftp.ncbi.nlm.nih.gov/refseq/TargetedLoci/"
# collection -> files on NCBI's server
COLLECTIONS = {
    "16s": ["Bacteria/bacteria.16SrRNA.fna.gz", "Archaea/archaea.16SrRNA.fna.gz"],
    "its": ["Fungi/fungi.ITS.fna.gz"],
}
SIZES = {"16s": "8 MB", "its": "3 MB"}
K = 12
CANDIDATES = 60
CACHE_VERSION = 1

_ENCODE = np.full(256, 4, dtype=np.uint8)
for _i, _b in enumerate(b"ACGT"):
    _ENCODE[_b] = _i
    _ENCODE[_b + 32] = _i  # lower case


def data_dir() -> Path:
    """$SANGERSCOPE_HOME/identify or ~/.sangerscope/identify."""
    home = os.environ.get("SANGERSCOPE_HOME")
    return (Path(home) if home else Path.home() / ".sangerscope") / "identify"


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
    return (data_dir() / f"{collection}.v{CACHE_VERSION}.npz").exists()


def download(collection: str) -> None:
    """Fetch the FASTA files from NCBI and store them in a compact form."""
    folder = data_dir()
    folder.mkdir(parents=True, exist_ok=True)
    titles, sequences = [], []
    for path in COLLECTIONS[collection]:
        request = urllib.request.Request(FTP + path, headers={"User-Agent": "sangerscope"})
        try:
            with urllib.request.urlopen(request, timeout=300) as response:
                raw = gzip.decompress(response.read())
        except (urllib.error.URLError, TimeoutError, OSError, EOFError) as ex:
            raise BlastError("The reference sequences could not be downloaded from NCBI. "
                             "Check the internet connection and try again.") from ex
        for record in raw.split(b"\n>"):
            header, _, body = record.lstrip(b">").partition(b"\n")
            if header:
                titles.append(header.decode("utf-8", errors="replace"))
                sequences.append(body.replace(b"\n", b"").replace(b"\r", b""))
    build(collection, titles, sequences)


def build(collection: str, titles: list[str], sequences: list[bytes]) -> None:
    """Store a collection of reference sequences in the compact form that search() reads."""
    folder = data_dir()
    folder.mkdir(parents=True, exist_ok=True)
    lengths = np.array([len(s) for s in sequences], dtype=np.int64)
    starts = np.concatenate([[0], np.cumsum(lengths + 1)[:-1]]).astype(np.int64)
    codes = _ENCODE[np.frombuffer(b"N".join(sequences), dtype=np.uint8)]
    target = folder / f"{collection}.v{CACHE_VERSION}.npz"
    partial = folder / f"{collection}.part.npz"
    np.savez_compressed(partial, codes=codes, starts=starts, lengths=lengths,
                        titles=np.array(titles, dtype=object).astype(str))
    partial.replace(target)
    _cache.pop(collection, None)


_cache: dict[str, Collection] = {}


def load(collection: str) -> Collection:
    if collection not in _cache:
        with np.load(data_dir() / f"{collection}.v{CACHE_VERSION}.npz") as data:
            titles = [str(t) for t in data["titles"]]
            accessions, names = zip(*(t.split(" ", 1) if " " in t else (t, t) for t in titles))
            _cache[collection] = Collection(list(names), list(accessions), data["codes"], data["starts"],
                                            data["lengths"])
    return _cache[collection]


def species_of(title: str) -> str:
    """'Escherichia coli strain U 5/41 16S ribosomal RNA, complete sequence' -> 'Escherichia coli'."""
    title = re.sub(r"^UNVERIFIED:\s*", "", title)
    words = re.split(r" (?:16S ribosomal|ITS region|internal transcribed|small subunit)", title)[0].split()
    count = 3 if words and words[0] in ("Candidatus", "uncultured", "unclassified") else 2
    return " ".join(words[:count])


def _kmers(codes: np.ndarray) -> np.ndarray:
    """12-base word codes at every position; -1 where the word holds anything but ACGT."""
    n = len(codes) - K + 1
    if n <= 0:
        return np.empty(0, dtype=np.int64)
    words = np.zeros(n, dtype=np.int64)
    bad = np.zeros(n, dtype=bool)
    for j in range(K):
        part = codes[j : j + n]
        bad |= part > 3
        words = (words << 2) | (part & 3)
    words[bad] = -1
    return words


def _reverse_complement(codes: np.ndarray) -> np.ndarray:
    out = codes[::-1].copy()
    known = out < 4
    out[known] = 3 - out[known]
    return out


def _candidates(db: Collection, query: np.ndarray) -> list[tuple[int, bool]]:
    """(sequence index, read is reverse-complemented) of the references sharing the most words with the read."""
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
    return [(int(i), bool(rev_count[i] > fwd_count[i])) for i in order if best[i] > 0]


def _aligner():
    from Bio.Align import PairwiseAligner

    aligner = PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score = 2
    aligner.mismatch_score = -3
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -2
    return aligner


def _align(aligner, query: str, target: str) -> tuple[float, int, int, int, float]:
    """identity %, alignment length, first and last query base, score of the best local alignment."""
    alignment = aligner.align(target, query)[0]
    target_blocks, query_blocks = alignment.aligned
    matches = 0
    for (t0, t1), (q0, q1) in zip(target_blocks, query_blocks):
        matches += sum(a == b != "N" for a, b in zip(target[t0:t1], query[q0:q1]))
    length = 0
    previous = None
    for (t0, t1), (q0, q1) in zip(target_blocks, query_blocks):
        if previous:
            length += max(t0 - previous[0], q0 - previous[1])
        length += t1 - t0
        previous = (t1, q1)
    first, last = int(query_blocks[0][0]) + 1, int(query_blocks[-1][1])
    return 100.0 * matches / max(length, 1), length, first, last, float(alignment.score)


def search(sequence: str, collection: str, database_name: str) -> Identification:
    if len(sequence) < 50:
        raise BlastError("The sequence is too short to identify (fewer than 50 bases after trimming).")
    if not is_downloaded(collection):
        download(collection)
    db = load(collection)
    query = _ENCODE[np.frombuffer(sequence.encode(), dtype=np.uint8)]
    aligner = _aligner()
    reverse_text = "".join("ACGTN"[c] for c in _reverse_complement(query))
    forward_text = "".join("ACGTN"[c] for c in query)
    hits = []
    for index, reverse in _candidates(db, query):
        target = "".join("ACGTN"[c] for c in db.sequence(index))
        read = reverse_text if reverse else forward_text
        identity, length, first, last, score = _align(aligner, read, target)
        title = db.names[index]
        hits.append(Hit(species=species_of(title), title=title, accession=db.accessions[index], identity=identity,
                        coverage=100.0 * (last - first + 1) / len(read), evalue=0.0, bit_score=score, aligned=length))
    hits.sort(key=lambda h: (-h.bit_score, -h.identity))
    result = Identification("", database_name, len(sequence), hits[:25])
    interpret(result)
    return result
