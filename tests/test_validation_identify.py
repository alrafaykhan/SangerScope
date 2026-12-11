"""Validation of organism identification with NCBI's real reference sequences.

For each organism, forward and reverse Sanger reads are simulated from one of
its NCBI RefSeq reference sequences, with random base-call errors and noisy
ends, written as .ab1 files and run through the whole identification path:
reading the trace, trimming, joining the two reads, searching and the
conclusion. A mixed sample (two organisms in one trace) must be reported.

The reference sets are downloaded from NCBI (about 190 MB with the viral
genomes), so this runs only when SANGERSCOPE_VALIDATE=1 is set, for example:

    SANGERSCOPE_VALIDATE=1 pytest tests/test_validation_identify.py -v

The test writes a summary table to validation_identify.tsv (or the file named
in SANGERSCOPE_VALIDATION_REPORT).
"""

from __future__ import annotations

import os
import random
import zlib

import pytest

from sangerscope import identify, localsearch
from sangerscope.trace import Trace
from synth import simulate_ab1

pytestmark = pytest.mark.skipif(os.environ.get("SANGERSCOPE_VALIDATE") != "1",
                                reason="set SANGERSCOPE_VALIDATE=1 to download NCBI's reference sets and validate")

DB = {c: name for name, (kind, c) in identify.DATABASES.items() if kind == identify.LOCAL}

# collection, organism (start of the reference title), expected best match (or a known group), expected level
CASES = [
    ("16s", "Staphylococcus aureus", "Staphylococcus aureus", "species"),
    ("16s", "Pseudomonas aeruginosa", "Pseudomonas aeruginosa", "species"),
    ("16s", "Enterococcus faecalis", "Enterococcus faecalis", "species"),
    ("16s", "Streptococcus pyogenes", "Streptococcus pyogenes", "species"),
    ("16s", "Streptococcus agalactiae", "Streptococcus agalactiae", "species"),
    ("16s", "Listeria monocytogenes", "Listeria monocytogenes", "species"),
    ("16s", "Haemophilus influenzae", "Haemophilus influenzae", "species"),
    ("16s", "Neisseria meningitidis", "Neisseria meningitidis", "species"),
    ("16s", "Clostridioides difficile", "Clostridioides difficile", "species"),
    ("16s", "Legionella pneumophila", "Legionella pneumophila", "species"),
    ("16s", "Helicobacter pylori", "Helicobacter pylori", "species"),
    ("16s", "Campylobacter jejuni", "Campylobacter jejuni", "species"),
    ("16s", "Salmonella enterica", "Salmonella enterica", "species"),
    ("16s", "Escherichia coli", "group:Escherichia coli / Shigella", "species"),
    ("16s", "Klebsiella pneumoniae", "group:Klebsiella pneumoniae complex", "species"),
    ("16s", "Bacillus cereus", "group:Bacillus cereus group", "species"),
    ("16s", "Acinetobacter baumannii", "group:Acinetobacter baumannii-calcoaceticus complex", "species"),
    ("16s", "Mycobacterium tuberculosis", "group:Mycobacterium tuberculosis complex", "species"),
    ("its", "Candida albicans", "Candida albicans", "species"),
    ("its", "Candida tropicalis", "Candida tropicalis", "species"),
    ("its", "Nakaseomyces glabratus", "Nakaseomyces glabratus", "species"),
    ("its", "Pichia kudriavzevii", "Pichia kudriavzevii", "species"),
    ("its", "Cryptococcus neoformans", "Cryptococcus neoformans", "species"),
    ("its", "Aspergillus niger", "group:Aspergillus section Nigri", "species"),
    ("its", "Trichophyton rubrum", "Trichophyton rubrum", "species"),
    ("its", "Aspergillus fumigatus", "group:Aspergillus section Fumigati", "species"),
    ("lsu", "Saccharomyces cerevisiae", "Saccharomyces cerevisiae", "species"),
    ("lsu", "Candidozyma auris", "Candidozyma auris", "species"),
    ("lsu", "Malassezia furfur", "Malassezia furfur", "species"),
    ("lsu", "Cryptococcus neoformans", "Cryptococcus neoformans", "species"),
    ("viral", "Severe acute respiratory syndrome coronavirus 2", "Severe acute respiratory syndrome coronavirus 2", "species"),
    ("viral", "Hepatitis B virus", "Hepatitis B virus", "species"),
    ("viral", "Human immunodeficiency virus 1", "Human immunodeficiency virus 1", "species"),
    ("viral", "Measles virus", "Measles virus", "species"),
    ("viral", "Zika virus", "Zika virus", "species"),
    ("viral", "Human papillomavirus type 16,", "Human papillomavirus type 16", "species"),
]

ERROR_RATE = 0.005
_report: list[str] = []


def _reference(collection: str, organism: str) -> str:
    if not localsearch.is_downloaded(collection):
        localsearch.download(collection)
    db = localsearch.load(collection)
    matches = [i for i, t in enumerate(db.names) if t.startswith(organism if organism.endswith(",") else organism + " ")
               or t.startswith(organism.rstrip(",") + ",")]
    assert matches, f"{organism} is not in the {collection} reference set"
    best = max(matches, key=lambda i: db.lengths[i])
    return "".join("ACGTN"[c] for c in db.sequence(best)).replace("N", "A")


def _with_errors(sequence: str, rng: random.Random) -> str:
    out = list(sequence)
    for _ in range(int(len(out) * ERROR_RATE)):
        k = rng.randrange(len(out))
        out[k] = rng.choice([b for b in "ACGT" if b != out[k]])
    return "".join(out)


def _reads(sequence: str, rng: random.Random, other: str | None = None) -> list[identify.Read]:
    """Forward and reverse reads of up to 800 bases from both ends of a region of up to 1,300 bases."""
    start = rng.randrange(0, max(1, len(sequence) - 1300))
    region = sequence[start : start + 1300]
    n = len(region)
    length = min(800, max(150, n * 2 // 3))
    forward = _with_errors(region[:length], rng)
    reverse = _with_errors(region[n - length :], rng).translate(str.maketrans("ACGT", "TGCA"))[::-1]
    second = other[: len(forward)] if other else forward
    reads = [identify.read_trace(*(lambda t: (t, t.suggested_trim()))(Trace.from_bytes(simulate_ab1(forward, second, rng))),
                                 "Forward")]
    if not other:
        trace = Trace.from_bytes(simulate_ab1(reverse, reverse, rng))
        reads.append(identify.read_trace(trace, trace.suggested_trim(), "Reverse"))
    return reads


@pytest.mark.parametrize("collection, organism, expected, level", CASES, ids=[c[1] for c in CASES])
def test_organism_is_identified(collection, organism, expected, level):
    rng = random.Random(zlib.crc32(organism.encode()))
    query = identify.build_query(_reads(_reference(collection, organism), rng))
    result = identify.identify(query.sequence, DB[collection])
    top = result.hits[0]
    _report.append("\t".join([collection, organism, query.description, top.species, f"{top.identity:.1f}",
                              f"{top.coverage:.0f}", result.level, result.group]))
    assert result.level == level, result.summary
    if expected.startswith("group:"):
        assert result.group == expected[6:], result.summary
    else:
        assert top.species.startswith(expected) or expected in result.close, result.summary
    assert not query.notes, query.notes


def test_mixed_sample_is_flagged():
    rng = random.Random(4)
    one = _reference("16s", "Staphylococcus aureus")
    two = _reference("16s", "Pseudomonas aeruginosa")
    reads = _reads(one, rng, other=two)
    query = identify.build_query(reads)
    assert any("more than one organism" in note for note in query.notes)


def teardown_module(module):
    if _report:
        path = os.environ.get("SANGERSCOPE_VALIDATION_REPORT", "validation_identify.tsv")
        header = "collection\torganism\tsequence_searched\tbest_match\tidentity\tcover\tlevel\tgroup\n"
        with open(path, "w", encoding="utf-8") as handle:
            handle.write(header + "\n".join(_report) + "\n")
