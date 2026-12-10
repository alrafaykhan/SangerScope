"""Organism identification: reading NCBI BLAST results and summarising them, without network access."""

import json

import pytest

from sangerscope import identify

DB_16S = "Bacteria and archaea: 16S rRNA, type strains"


def blast_json(hits, query_len=500):
    return json.dumps({"BlastOutput2": [{"report": {"results": {"search": {"query_len": query_len, "hits": [
        {"description": [{"title": title, "sciname": name, "accession": acc}],
         "hsps": [{"identity": ident, "align_len": length, "query_from": 1, "query_to": length,
                   "evalue": 0.0, "bit_score": bits}]}
        for name, title, acc, ident, length, bits in hits
    ]}}}}]})


def run_fetch(monkeypatch, hits, query_len=500, database=DB_16S):
    monkeypatch.setattr(identify, "_request", lambda params, timeout=120: blast_json(hits, query_len))
    return identify.fetch("RID1", database)


def test_species_level_match(monkeypatch):
    result = run_fetch(monkeypatch, [
        ("Escherichia coli", "Escherichia coli strain U 5/41 16S", "NR_024570.1", 499, 500, 920),
        ("Escherichia fergusonii", "Escherichia fergusonii 16S", "NR_027549.1", 488, 500, 880),
    ])
    assert result.level == "species"
    assert result.hits[0].identity == pytest.approx(99.8) and result.hits[0].coverage == pytest.approx(100)
    assert result.summary.startswith("Best match: Escherichia coli") and not result.close


def test_species_that_cannot_be_told_apart(monkeypatch):
    result = run_fetch(monkeypatch, [
        ("Escherichia coli", "E. coli 16S", "NR_1.1", 500, 500, 924),
        ("Shigella flexneri", "S. flexneri 16S", "NR_2.1", 499, 500, 920),
    ])
    assert result.close == ["Shigella flexneri"] and "cannot tell them apart" in result.summary


def test_genus_and_no_match(monkeypatch):
    genus = run_fetch(monkeypatch, [("Bacillus subtilis", "B. subtilis", "NR_3.1", 490, 500, 850)])
    assert genus.level == "genus" and "genus Bacillus" in genus.summary
    low = run_fetch(monkeypatch, [("Bacillus subtilis", "B. subtilis", "NR_3.1", 450, 500, 600)])
    assert low.level == "low"
    partial = run_fetch(monkeypatch, [("Bacillus subtilis", "B. subtilis", "NR_3.1", 100, 100, 180)])
    assert partial.level == "none"


def test_submit_reads_request_id(monkeypatch):
    page = "<!--QBlastInfoBegin\n    RID = ABC123XYZ\n    RTOE = 42\nQBlastInfoEnd-->"
    monkeypatch.setattr(identify, "_request", lambda params, timeout=120: page)
    assert identify.submit("ACGT" * 30, DB_16S) == ("ABC123XYZ", 42)
    with pytest.raises(identify.BlastError):
        identify.submit("ACGT", DB_16S)
