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


# ----------------------------------------------------------------------------- reads: joining, mixed samples, reports

def _traces(sequence, other=None, seed=1):
    """A forward and a reverse trace file of `sequence` (reads 5'->3' from both ends, overlapping in the middle)."""
    import random

    from synth import simulate_ab1

    from sangerscope.trace import Trace

    rng = random.Random(seed)
    n = len(sequence)
    fwd = sequence[: n * 2 // 3]
    rev = sequence[n // 3 :].translate(str.maketrans("ACGT", "TGCA"))[::-1]
    fwd2 = other[: len(fwd)] if other else fwd
    rev2 = other[n // 3 :].translate(str.maketrans("ACGT", "TGCA"))[::-1][: len(rev)] if other else rev
    return (Trace.from_bytes(simulate_ab1(fwd, fwd2, rng)), Trace.from_bytes(simulate_ab1(rev, rev2, rng)))


def test_forward_and_reverse_reads_are_joined(small_collection):
    base, _ = small_collection
    sequence = base[100:1300]
    fwd, rev = _traces(sequence)
    reads = [identify.read_trace(fwd, fwd.suggested_trim(), "Forward", "s_F.ab1"),
             identify.read_trace(rev, rev.suggested_trim(), "Reverse", "s_R.ab1")]
    query = identify.build_query(reads)
    assert query.overlap > 300 and "combined" in query.description and not query.notes
    assert len(query.sequence) > len(reads[0].sequence) + 300
    assert query.sequence in sequence  # the joined read is the original sequence (without the trimmed ends)
    result = identify.identify(query.sequence, DB_16S)
    assert result.hits[0].species == "Escherichia coli" and result.hits[0].identity == pytest.approx(100)


def test_reads_that_do_not_overlap_are_searched_alone(small_collection):
    base, others = small_collection
    fwd, _ = _traces(base[:900])
    _, rev = _traces(others[0][:900])
    query = identify.build_query([identify.read_trace(fwd, fwd.suggested_trim(), "Forward"),
                                  identify.read_trace(rev, rev.suggested_trim(), "Reverse")])
    assert any("do not overlap" in n for n in query.notes) and query.overlap == 0


def test_mixed_sample_is_reported(small_collection):
    base, others = small_collection
    fwd, rev = _traces(base[:900], other=others[1][:900])
    read = identify.read_trace(fwd, fwd.suggested_trim(), "Forward", "mix_F.ab1")
    assert read.mixed > identify.MIXED_POOR
    query = identify.build_query([read])
    assert "more than one organism" in query.notes[0] and query.possibly_mixed
    from sangerscope import idreport

    sample = idreport.Sample("mix", query=query, result=identify.identify(query.sequence, DB_16S))
    assert sample.status.startswith("Check: possibly mixed sample")
    pure = identify.read_trace(*(lambda t: (t, t.suggested_trim()))(_traces(base[:900])[0]), "Forward")
    assert pure.mixed < identify.MIXED_CHECK


def test_lookalike_group_and_genus_summary(monkeypatch):
    result = run_fetch(monkeypatch, [
        ("Escherichia coli", "E. coli 16S", "NR_1.1", 497, 500, 924),
        ("Shigella flexneri", "S. flexneri 16S", "NR_2.1", 496, 500, 920),
    ])
    assert result.group == "Escherichia coli / Shigella" and "ipaH" in result.group_advice
    assert result.genus_summary == "The best matches belong to the genera Escherichia and Shigella."
    same = run_fetch(monkeypatch, [
        ("Staphylococcus aureus", "S. aureus", "NR_3.1", 500, 500, 924),
        ("Staphylococcus argenteus", "S. argenteus", "NR_4.1", 498, 500, 920),
    ])
    assert same.genus_summary == "All the best matches are in the genus Staphylococcus." and not same.group


def test_identification_report_and_table(small_collection):
    from sangerscope import idreport

    base, _ = small_collection
    fwd, rev = _traces(base[100:1300])
    reads = [identify.read_trace(t, t.suggested_trim(), label) for t, label in ((fwd, "Forward"), (rev, "Reverse"))]
    sample = idreport.Sample("isolate 7", ["7_F.ab1", "7_R.ab1"], identify.build_query(reads))
    sample.result = identify.identify(sample.query.sequence, DB_16S)
    failed = idreport.Sample("isolate 8", ["8_F.ab1"], error="The trace file could not be read.")
    pdf = idreport.to_pdf(sample, "R. Khan")
    assert pdf.startswith(b"%PDF") and len(pdf) > 2000
    assert idreport.to_pdf(failed).startswith(b"%PDF")
    table = idreport.to_tsv([sample, failed]).splitlines()
    assert table[0].split("\t")[:3] == ["sample", "result", "best_match"]
    assert table[1].split("\t")[:3] == ["isolate 7", "Species-level match", "Escherichia coli"]
    assert "could not be read" in table[2]
    assert "downloaded" in sample.result.database_info


def test_reference_set_can_be_updated(small_collection):
    from sangerscope import localsearch

    first = localsearch.load("16s")
    assert localsearch.info("16s")["sequences"] == 32
    localsearch.build("16s", ["NR_9.1 Bacillus solus 16S ribosomal RNA"], [b"ACGT" * 100])
    assert localsearch.load("16s") is not first and localsearch.info("16s")["sequences"] == 1


def test_short_chance_matches_are_not_reported_as_a_match(monkeypatch):
    from sangerscope import idreport

    result = run_fetch(monkeypatch, [("Leifsonia shinshuensis", "L. shinshuensis 16S", "NR_1.1", 16, 16, 32)],
                       query_len=203)
    assert result.level == "none"
    assert "cover only 8%" in result.summary and "16 of 203" in identify.aligned_bases(result.hits[0], 203)
    sample = idreport.Sample("s", query=identify.Query("A" * 203, "forward read: 203 bases", []), result=result)
    row = idreport.rows([sample])[0]
    assert row["result"] == "No match" and row["best_match"] == "" and row["identity"] == ""
