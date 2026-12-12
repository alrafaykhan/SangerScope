"""Known-variant genotyping, coverage, resistance mutations, primers, CRISPR editing, distance trees, plate maps,
the history and the laboratory report settings, on simulated traces."""

import random

import pytest

from sangerscope import coverage as cov
from sangerscope.analysis import analyze
from sangerscope.reference import Reference
from synth import Edit, make_reads, make_reference, simulate_ab1

LAYOUT = (120, 211, 260, 239, 180, 150, 120)
EXON1 = 120  # 0-based position of c.1


@pytest.fixture(scope="module")
def synthetic():
    return make_reference(random.Random(11), LAYOUT)


@pytest.fixture
def home(tmp_path, monkeypatch):
    monkeypatch.setenv("SANGERSCOPE_HOME", str(tmp_path))
    return tmp_path


def _analyse(synthetic, edits, region=(60, 520), seed=5):
    fwd, rev = make_reads(synthetic, edits, region, random.Random(seed))
    return analyze(Reference.from_fasta_text(synthetic.fasta, "synthetic.fasta"), fwd, rev)


def _other(base):
    return "C" if base != "C" else "T"


# ----------------------------------------------------------------------------- known variants and coverage

def test_known_variants_are_genotyped(synthetic):
    seq = synthetic.sequence
    het_pos, hom_pos, ref_pos = EXON1 + 99, EXON1 + 149, EXON1 + 59  # c.100, c.150, c.60
    het_alt, hom_alt = _other(seq[het_pos]), _other(seq[hom_pos])
    result = _analyse(synthetic, [Edit(het_pos, het_pos + 1, het_alt, hetero=True), Edit(hom_pos, hom_pos + 1, hom_alt)])
    wanted = [f"c.100{seq[het_pos]}>{het_alt}", f"c.150{seq[hom_pos]}>{hom_alt}", f"c.60{seq[ref_pos]}>{_other(seq[ref_pos])}",
              f"c.60{_other(seq[ref_pos])}>{seq[ref_pos]}", "c.205del", "c.1000A>G", "rubbish"]
    calls = {c.variant: c for c in cov.check_known(result, wanted)}
    assert calls[wanted[0]].status == cov.PRESENT_HET
    assert calls[wanted[1]].status == cov.PRESENT_HOM
    assert calls[wanted[2]].status == cov.ABSENT and calls[wanted[2]].quality >= 20
    assert calls[wanted[3]].status == cov.CHECK and "not" in calls[wanted[3]].detail  # wrong reference base
    assert calls["c.205del"].status == cov.ABSENT
    assert calls["c.1000A>G"].status == cov.NOT_COVERED
    assert calls["rubbish"].status == cov.INVALID


def test_known_deletion_is_found(synthetic):
    pos = EXON1 + 150
    result = _analyse(synthetic, [Edit(pos, pos + 3, "")])
    name = result.variants[0].hgvs
    assert cov.check_known(result, [name])[0].status == cov.PRESENT_HOM


def test_known_deletion_in_a_repeat_is_found_under_any_of_its_names(synthetic):
    seq = synthetic.sequence
    pos = next(i for i in range(EXON1 + 100, EXON1 + 200) if seq[i] == seq[i + 1] == seq[i + 2])
    result = _analyse(synthetic, [Edit(pos, pos + 1, "")])
    variant = result.variants[0]
    names = [n.strip() for n in variant.equivalent_expressions.replace(",", ";").split(";") if n.strip()]
    assert names, "a deletion in a run of identical bases has other names"
    for name in [variant.hgvs] + names:
        assert cov.check_known(result, [name])[0].status == cov.PRESENT_HOM, name


def test_variant_names_are_normalised():
    assert cov.parse_list("NM_000546.5(TP53):c.743G>A, 744G>A;\nc.357_368del") == ["c.743G>A", "c.744G>A", "c.357_368del"]


def test_coverage_statement(synthetic):
    result = _analyse(synthetic, [])
    summary = cov.coverage(result)
    assert summary.ranges and summary.ranges[0][0].startswith("c.-")
    assert summary.coding_total == 211 + 239 + 150
    assert summary.coding_analysed == 211
    assert "No variant was detected" in summary.statement and "Coding bases analysed" in summary.statement
    assert summary.segments[0].analysed == 211  # the whole first coding part is read


def test_amplicons_of_one_patient_are_combined(synthetic):
    first = _analyse(synthetic, [], region=(60, 520))
    second = _analyse(synthetic, [], region=(560, 1020), seed=7)
    together = cov.combined(first.reference, [first, second])
    alone = cov.combined(first.reference, [first])
    assert together["coding_analysed"] > alone["coding_analysed"]
    assert together["coding_total"] == 600 and len(together["exons"]) == 3


# ----------------------------------------------------------------------------- resistance

def _gene_reference(rng, codon, triplet, gene, organism, length=1500):
    coding = [rng.choice("ACG") + rng.choice("ACGT") + rng.choice("ACGT") for _ in range(length // 3)]
    coding[0] = "ATG"
    coding[codon - 1] = triplet
    flank = "".join(rng.choice("acgt") for _ in range(300))
    text = f">NC_TEST.1({gene}) {organism} | test gene\n{flank}{''.join(coding)}{flank}\n"
    return Reference.from_fasta_text(text, f"NC_TEST.1({gene}).fasta")


def test_rifampicin_resistance_mutation_is_reported():
    from sangerscope import resistance

    rng = random.Random(2)
    reference = _gene_reference(rng, 450, "TCG", "rpoB", "Mycobacterium tuberculosis H37Rv")
    reference.codon_table = 11
    g = reference.cdna_start[0] + 449 * 3  # first base of codon 450 (1-based)
    mutated = reference.sequence.upper()[: g] + "T" + reference.sequence.upper()[g + 1 :]
    region = mutated[g - 350 : g + 350]
    result = analyze(reference, simulate_ab1(region, region, rng), None)
    assert [v.protein for v in result.variants] == ["p.(Ser450Leu)"]
    hits = resistance.annotate(result)
    assert hits and hits[0].drug == "Rifampicin" and "WHO" in hits[0].source
    assert "Rifampicin" in resistance.catalogue_note(reference)
    # the same change in another organism is not reported
    other = _gene_reference(random.Random(2), 450, "TCG", "rpoB", "Bacillus subtilis 168")
    assert resistance.rules_for(other) == []


# ----------------------------------------------------------------------------- primers

def test_primers_flank_the_target(synthetic):
    pytest.importorskip("primer3")
    from sangerscope import primers

    reference = Reference.from_fasta_text(synthetic.fasta, "synthetic.fasta")
    targets = primers.targets(reference)
    assert [t[0].split(" (")[0] for t in targets] == ["Coding part 1", "Coding part 2", "Coding part 3"]
    label, first, last = targets[1]
    pairs = primers.design(reference, first, last, label)[0]
    best = pairs[0]
    assert 350 <= best.product <= 900
    assert best.left_start + len(best.left) - 1 <= first - primers.MARGIN
    assert best.right_start - len(best.right) + 1 >= last + primers.MARGIN
    seq = reference.sequence.upper()
    assert seq[best.left_start - 1 : best.left_start - 1 + len(best.left)] == best.left
    assert primers.c_notation(reference, first) == "c.212" and primers.c_notation(reference, 1) == "c.-120"


def test_primers_respect_shortened_introns():
    pytest.importorskip("primer3")
    from sangerscope import primers

    rng = random.Random(4)
    parts = ["".join(rng.choice("acgt") for _ in range(300)), "".join(rng.choice("ACGT") for _ in range(150)),
             "".join(rng.choice("acgt") for _ in range(600)), "".join(rng.choice("ACGT") for _ in range(150)),
             "".join(rng.choice("acgt") for _ in range(300))]
    reference = Reference.from_fasta_text(">x\n" + "".join(parts) + "\n", "NM_000001.1(TEST).fasta")
    assert primers._cut_points(reference) == [450 + 300]
    with pytest.raises(primers.PrimerError, match="shortened intron"):
        primers.design(reference, 400, 1150)
    for pairs in (primers.design(reference, 301, 450)[0], primers.design(reference, 1051, 1200)[0]):
        cut = 750
        assert not (pairs[0].left_start < cut < pairs[0].right_start)


# ----------------------------------------------------------------------------- CRISPR

@pytest.fixture(scope="module")
def site():
    rng = random.Random(3)
    seq = list("".join(rng.choice("ACGT") for _ in range(700)))
    seq[320:323] = list("AGG")
    seq = "".join(seq)
    return seq, seq[300:320], 317


def _trace(a, b, seed):
    from sangerscope.trace import Trace

    return Trace.from_bytes(simulate_ab1(a, b, random.Random(seed)))


def test_crispr_editing_is_quantified(site):
    from sangerscope import crispr

    seq, guide, cut = site
    control = _trace(seq, seq, 1)
    unedited = crispr.analyse(control, _trace(seq, seq, 2), guide)
    assert unedited.efficiency < 0.03 and unedited.r_squared > 0.95 and unedited.cut == cut
    deletion = crispr.analyse(control, _trace(seq, seq[:cut] + seq[cut + 2 :], 3), guide)
    assert dict(deletion.components)[-2] == pytest.approx(0.5, abs=0.08)
    assert deletion.efficiency == pytest.approx(0.5, abs=0.08)
    insertion = crispr.analyse(control, _trace(seq, seq[:cut] + "G" + seq[cut:], 4), guide)
    assert dict(insertion.components)[1] == pytest.approx(0.5, abs=0.08) and insertion.inserted_base == "G"
    reverse_guide = guide.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    assert crispr.analyse(control, _trace(seq, seq, 5), reverse_guide).strand == -1
    with pytest.raises(crispr.CrisprError, match="not found"):
        crispr.analyse(control, _trace(seq, seq, 6), "ACGTACGTACGTACGTACGT")
    assert crispr.to_pdf("e.ab1", "c.ab1", deletion).startswith(b"%PDF")
    assert crispr.to_tsv([("e.ab1", deletion, ""), ("x.ab1", None, "bad")]).count("\n") == 3


def test_nnls_matches_a_known_solution():
    import numpy as np

    from sangerscope.crispr import nnls

    a = np.array([[1.0, 0.0], [0.0, 1.0], [1.0, 1.0]])
    x = nnls(a, a @ np.array([0.3, 0.7]))
    assert x == pytest.approx([0.3, 0.7], abs=1e-9)
    assert (nnls(a, np.array([-1.0, 2.0, 1.0])) >= 0).all()


# ----------------------------------------------------------------------------- tree, plate, history, lab settings

def test_distance_tree():
    from sangerscope import tree
    from sangerscope.identify import Hit

    rng = random.Random(8)
    base = "".join(rng.choice("ACGT") for _ in range(400))

    def mutate(s, n):
        s = list(s)
        for k in rng.sample(range(len(s)), n):
            s[k] = "A" if s[k] != "A" else "C"
        return "".join(s)

    hits = [Hit(f"Genus species{k}", "", f"NR_{k}", 99, 100, 0, 800 - k, 400, segment=mutate(base, 2 + 8 * k))
            for k in range(4)]
    data = tree.build(mutate(base, 1), hits)
    closest = tree.closest_table(data)
    assert closest[0]["Organism"] == "Genus species0" and len(data.names) == 5
    assert tree.figure(data) is not None


def test_plate_wells():
    from sangerscope import plate

    assert plate.well_of("P01_F_A01.ab1") == "A01"
    assert plate.well_of("sample-R_H12_003.ab1") == "H12"
    assert plate.well_of("isolate7_F.ab1") is None
    assert plate.figure({"A01": ("good", "ok"), "B03": ("failed", "x")}) is not None


def test_history(home):
    from sangerscope import history, labsettings

    record = history.add("variants", ["S1"], "NM_000546.5(TP53)", "1 variant: c.743G>A", {"S1_report.pdf": b"%PDF-1.4"},
                         "R. Khan")
    assert record is not None and (record.folder / "S1_report.pdf").exists()
    history.add("identify", ["Isolate 7"], "16S", "Staphylococcus aureus", {"t.tsv": "a\tb\n"})
    assert [r.samples for r in history.search("c.743")] == [["S1"]]
    assert len(history.search(kind="identify")) == 1 and len(history.records()) == 2
    assert history.read_file(record, "S1_report.pdf") == b"%PDF-1.4"
    history.delete(record)
    assert len(history.records()) == 1
    labsettings.save({**labsettings.DEFAULTS, "keep_history": False})
    assert history.add("variants", ["S2"], "x", "y", {}) is None


def test_lab_settings_in_reports(home, synthetic):
    from sangerscope import labsettings
    from sangerscope.export import to_pdf_report

    labsettings.save({**labsettings.DEFAULTS, "lab_name": "Molecular Diagnostics", "address": "Street 1\nCity",
                      "show_signatures": True, "footer_note": "Reviewed."})
    from pathlib import Path

    labsettings.save_logo((Path(__file__).parent.parent / "sangerscope" / "assets" / "icon.png").read_bytes(), "logo.png")
    assert labsettings.load()["lab_name"] == "Molecular Diagnostics" and labsettings.logo_path().suffix == ".png"
    result = _analyse(synthetic, [])
    calls = cov.check_known(result, ["c.100A>G"])
    pdf = to_pdf_report(result, "f.ab1", "r.ab1", "S1", "R. Khan", known=calls)
    assert pdf.startswith(b"%PDF") and len(pdf) > 5000
    labsettings.save_logo(None)
    assert labsettings.logo_path() is None


def test_cli_crispr_and_primers(site, tmp_path, capsys):
    from sangerscope.cli import main

    seq, guide, cut = site
    (tmp_path / "c.ab1").write_bytes(simulate_ab1(seq, seq, random.Random(1)))
    (tmp_path / "e.ab1").write_bytes(simulate_ab1(seq, seq[:cut] + seq[cut + 3 :], random.Random(2)))
    assert main(["crispr", str(tmp_path / "c.ab1"), str(tmp_path / "e.ab1"), "--guide", guide,
                 "--out", str(tmp_path / "t.tsv")]) == 0
    assert "editing efficiency" in capsys.readouterr().err
    assert (tmp_path / "t.tsv").read_text().splitlines()[1].startswith("e.ab1\t")


def test_distant_variants_are_not_combined_and_deletions_count_as_read(synthetic):
    seq = synthetic.sequence
    snv, deletion = EXON1 + 40, EXON1 + 160
    result = _analyse(synthetic, [Edit(snv, snv + 1, _other(seq[snv])), Edit(deletion, deletion + 3, "")])
    assert len(result.variants) == 2
    assert all(not v.combined_expression for v in result.variants)  # 120 bases apart: two separate variants
    summary = cov.coverage(result)
    assert len(summary.ranges) == 1  # the deleted bases do not split the analysed region
    assert summary.segments[0].analysed == 211


def test_adjacent_homozygous_variants_are_still_combined(synthetic):
    seq = synthetic.sequence
    pos = EXON1 + 100
    result = _analyse(synthetic, [Edit(pos, pos + 1, _other(seq[pos])), Edit(pos + 1, pos + 2, _other(seq[pos + 1]))])
    assert any("delins" in v.combined_expression for v in result.variants)
