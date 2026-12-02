"""Automated ACMG evidence: criteria, points and classes, without network access."""

from types import SimpleNamespace

import pytest

from sangerscope import acmg
from sangerscope.reference import Reference

# three exons: 11-40, 61-90, 111-140
REF = Reference("NM_1.1(TEST)", "a" * 200, [11, 61, 111], [40, 90, 140])


def variant(consequence, g=20):
    return SimpleNamespace(consequence=consequence, g_index=g)


def test_point_classes():
    assert [acmg.classify(p) for p in (10, 6, 5, 0, -1, -6, -7)] == [
        "Pathogenic", "Likely pathogenic", "Uncertain significance", "Uncertain significance",
        "Likely benign", "Likely benign", "Benign",
    ]
    assert acmg.classify(12, stand_alone_benign=True) == "Benign"


def test_null_variant_with_nonsense_mediated_decay():
    r = acmg.evaluate(variant("nonsense", g=20), REF, af=0.0, revel=None, clinvar=[])
    assert [c.code for c in r.criteria] == ["PVS1", "PM2_Supporting"]
    assert r.label == "Likely pathogenic (+9)"


@pytest.mark.parametrize("g", [120, 80])  # last exon; last 50 bases of the penultimate exon
def test_null_variant_escaping_nonsense_mediated_decay(g):
    r = acmg.evaluate(variant("frameshift", g=g), REF, af=0.0, revel=None, clinvar=[])
    assert r.criteria[0].code == "PVS1_Moderate" and r.points == 3


def test_missense_with_revel():
    strong = acmg.evaluate(variant("missense"), REF, af=0.0, revel=0.95, clinvar=[])
    assert [c.code for c in strong.criteria] == ["PP3_Strong", "PM2_Supporting"] and strong.points == 5
    benign = acmg.evaluate(variant("missense"), REF, af=0.02, revel=0.1, clinvar=[])
    assert [c.code for c in benign.criteria] == ["BP4_Moderate", "BS1"]
    assert benign.label == "Likely benign (-6)"
    between = acmg.evaluate(variant("missense"), REF, af=0.001, revel=0.5, clinvar=[])
    assert between.criteria == [] and between.label == "Uncertain significance (+0)"


def test_common_variant_is_benign_by_ba1():
    r = acmg.evaluate(variant("nonsense"), REF, af=0.2, revel=None, clinvar=[])
    assert "BA1" in r.codes and r.classification == "Benign"


def test_unknown_frequency_is_not_scored():
    r = acmg.evaluate(variant("missense"), REF, af=None, revel=0.7, clinvar=[])
    assert r.codes == "PP3" and any("gnomAD could not be read" in n for n in r.notes)


def test_clinvar_summary():
    assert acmg.summarise_clinvar(["Pathogenic", "Pathogenic", "Likely pathogenic"]) == "Pathogenic (3 records)"
    assert acmg.summarise_clinvar(["Benign", "Pathogenic"]).startswith("Conflicting")
    assert acmg.summarise_clinvar([]) == ""


def test_gnomad_absent_variant_counts_as_frequency_zero(monkeypatch):
    answer = {"errors": [{"message": "Variant not found"}],
              "data": {"v0": None, "v1": {"exome": {"ac": 10, "an": 1000}, "genome": {"ac": 0, "an": 1000}}}}
    monkeypatch.setattr(acmg, "_post", lambda *a, **k: answer)
    assert acmg.gnomad_frequencies(["1-1-A-T", "1-2-C-G"]) == {"1-1-A-T": 0.0, "1-2-C-G": 0.005}
