"""Peak-shape verdicts at different variant levels, on simulated traces with realistic peak-height variation."""

import math
import random

import pytest

import synth
from sangerscope import peakshape as P
from sangerscope.abif import write_abif
from sangerscope.trace import Trace


def _trace(seq, pos, alt, share, rng, pullup=0.0):
    """A trace of `seq` where `share` of the signal at `pos` is base `alt`; peak heights vary by about 25%."""
    sp, lead = synth.PEAK_SPACING, synth.LEAD
    length = lead + len(seq) * sp + lead
    signal = {b: [0.0] * length for b in "ACGT"}
    half = 8
    kernel = [math.exp(-0.5 * (d / 2.6) ** 2) for d in range(-half, half + 1)]
    for i, base in enumerate(seq):
        centre = lead + i * sp
        height = 1000 * max(0.3, rng.gauss(1, 0.25))
        parts = [(base, height * (1 - share)), (alt, height * share)] if i == pos else [(base, height)]
        if pullup and base == seq[pos]:
            parts.append((alt, pullup * height))
        for b, h in parts:
            for d in range(-half, half + 1):
                signal[b][centre + d] += h * kernel[d + half]
    traces = {b: [int(v + rng.uniform(0, 15)) for v in signal[b]] for b in "ACGT"}
    return Trace.from_bytes(write_abif(traces, seq, [lead + i * sp for i in range(len(seq))], [50] * len(seq)))


@pytest.mark.parametrize("share", [0.5, 0.3, 0.24, 0.15])
def test_real_heterozygotes_at_any_level_look_typical(share):
    rng = random.Random(int(share * 100))
    verdicts = []
    for _ in range(30):
        seq = "".join(rng.choice("ACGT") for _ in range(120))
        alt = rng.choice([b for b in "ACGT" if b != seq[60]])
        verdicts.append(P.assess_double_peak(_trace(seq, 60, alt, share, rng), 60).verdict)
    assert verdicts.count(P.OK) >= 27, verdicts  # low-level (mosaic) variants are not penalised


def test_bleed_through_is_rejected():
    rng = random.Random(9)
    for _ in range(20):
        seq = "".join(rng.choice("ACGT") for _ in range(120))
        seq = seq[:60] + "G" + seq[61:]
        assert P.assess_double_peak(_trace(seq, 60, "A", 0.0, rng, pullup=0.25), 60).verdict == P.FAIL
