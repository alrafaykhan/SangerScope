"""Answers of the online services in unexpected forms must not stop an analysis."""

from sangerscope import acmg


def test_gnomad_answer_with_a_list_of_variants(monkeypatch):
    answer = {"data": {
        "v0": [{"exome": {"ac": 3, "an": 1000}, "genome": None}, {"exome": {"ac": 1, "an": 1000}, "genome": {"ac": 0, "an": 500}}],
        "v1": {"exome": {"ac": 10, "an": 100000}, "genome": {"ac": 5, "an": 50000}},
        "v2": None,
    }}
    monkeypatch.setattr(acmg, "_post", lambda *a, **k: answer)
    out = acmg.gnomad_frequencies(["17-1-A-G", "17-2-C-T", "17-3-G-A"])
    assert out["17-1-A-G"] == 4 / 2500
    assert out["17-2-C-T"] == 15 / 150000
    assert out["17-3-G-A"] == 0.0


def test_gnomad_odd_answers_do_not_raise(monkeypatch):
    for answer in ({"data": {"v0": "text"}}, {"data": {"v0": [None, 5]}}, {"data": {"v0": {"exome": [{"ac": 2, "an": 10}]}}}):
        monkeypatch.setattr(acmg, "_post", lambda *a, answer=answer, **k: answer)
        assert acmg.gnomad_frequencies(["17-1-A-G"])["17-1-A-G"] >= 0
