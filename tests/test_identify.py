"""Organism identification: reading NCBI BLAST results and summarising them, without network access."""

import json

import pytest

from sangerscope import identify

DB_16S = "Bacteria and archaea: 16S rRNA, type strains"
DB_VIRUS = "Viruses: all virus sequences in GenBank (NCBI BLAST)"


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
    assert identify.submit("ACGT" * 30, DB_VIRUS) == ("ABC123XYZ", 42)
    with pytest.raises(identify.BlastError):
        identify.submit("ACGT", DB_VIRUS)


def test_busy_ncbi_is_reported_at_once(monkeypatch):
    page = "<!--QBlastInfoBegin\n    RID = ABC123XYZ\n    RTOE = 26778\nQBlastInfoEnd-->"
    monkeypatch.setattr(identify, "_request", lambda params, timeout=120: page)
    monkeypatch.setattr(identify.time, "sleep", lambda s: pytest.fail("should not wait"))
    with pytest.raises(identify.BlastError, match="about 7 hours.*RID=ABC123XYZ"):
        identify.identify("ACGT" * 30, DB_VIRUS)


def test_web_search_link_carries_the_sequence():
    url = identify.web_search_url("ACGTACGT", DB_16S)
    assert "QUERY=ACGTACGT" in url and "16S_ribosomal_RNA" in url and "PAGE_TYPE=BlastSearch" in url


# ----------------------------------------------------------------------------- search on this computer

def _random_sequence(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


@pytest.fixture
def small_collection(tmp_path, monkeypatch):
    import random

    from sangerscope import localsearch

    monkeypatch.setenv("SANGERSCOPE_HOME", str(tmp_path))
    localsearch._cache.clear()
    rng = random.Random(3)
    base = _random_sequence(rng, 1400)
    sister = list(base)
    for i in range(0, 1400, 140):  # 10 differences: 99.3% identical
        sister[i] = "A" if sister[i] != "A" else "C"
    others = [_random_sequence(rng, 1400) for _ in range(30)]
    titles = ["NR_000001.1 Escherichia coli strain K-12 16S ribosomal RNA, complete sequence",
              "NR_000002.1 Shigella flexneri 16S ribosomal RNA, partial sequence"]
    titles += [f"NR_1{i:05d}.1 Bacillus species{i} 16S ribosomal RNA, partial sequence" for i in range(30)]
    localsearch.build("16s", titles, [s.encode() for s in [base, "".join(sister)] + others])
    yield base, others
    localsearch._cache.clear()


def test_local_search_finds_the_species_on_both_strands(small_collection):
    from sangerscope import localsearch

    base, _ = small_collection
    read = list(base[200:700])
    read[100] = "T" if read[100] != "T" else "G"
    read = "".join(read)
    for query in (read, read[::-1].translate(str.maketrans("ACGT", "TGCA"))):
        result = identify.identify(query, DB_16S)
        top = result.hits[0]
        assert top.species == "Escherichia coli" and top.accession == "NR_000001.1"
        assert top.identity == pytest.approx(99.8) and top.coverage == pytest.approx(100)
        assert result.level == "species" and result.url == ""
    assert localsearch.species_of("UNVERIFIED: Candidatus Foo bar ITS region") == "Candidatus Foo bar"


def test_local_search_without_a_match(small_collection):
    import random

    result = identify.identify(_random_sequence(random.Random(99), 400), DB_16S)
    assert result.level in ("none", "low")



def test_virus_search_drops_non_viral_records(monkeypatch):
    import io

    taxonomy = json.dumps({"result": {"uids": ["562", "10710"], "562": {"division": "enterobacteria"},
                                      "10710": {"division": "phages"}}}).encode()
    monkeypatch.setattr(identify.urllib.request, "urlopen", lambda request, timeout=60: io.BytesIO(taxonomy))
    hits = [identify.Hit("Escherichia coli", "E. coli chromosome", "CP1", 99.6, 100, 0, 900, 500, taxid=562),
            identify.Hit("Escherichia phage lambda", "lambda", "NC_001416", 97.0, 100, 0, 850, 500, taxid=10710)]
    assert [h.species for h in identify.only_viruses(hits)] == ["Escherichia phage lambda"]
