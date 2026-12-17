"""Colour-coded clinical significance in the variant tables (as in VCFScope)."""

from sangerscope.app import PEAK_SHAPE, QUALITY, clinical_flag


def test_clinical_significance_dots():
    assert clinical_flag("Pathogenic") == "🔴 Pathogenic"
    assert clinical_flag("Likely pathogenic").startswith("🔴")
    assert clinical_flag("Pathogenic/Likely pathogenic").startswith("🔴")
    assert clinical_flag("Likely_pathogenic").startswith("🔴")
    assert clinical_flag("Uncertain significance").startswith("🟠")
    assert clinical_flag("Conflicting classifications of pathogenicity").startswith("🟠")
    assert clinical_flag("Benign/Likely benign").startswith("🟢")
    assert clinical_flag("Likely benign").startswith("🟢")
    # a mixed assertion is not called pathogenic; other labels stay as they are
    assert not clinical_flag("Pathogenic/Benign").startswith("🔴")
    assert clinical_flag("drug response") == "drug response"
    assert clinical_flag("—") == "—" and clinical_flag("") == ""


def test_quality_dots():
    assert QUALITY["good"].startswith("🟢") and QUALITY["check"].startswith("🟠") and QUALITY["poor"].startswith("🔴")
    assert PEAK_SHAPE["typical"].startswith("🟢") and PEAK_SHAPE["not typical"].startswith("🔴")
