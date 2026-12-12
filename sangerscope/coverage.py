"""What part of the reference was read well, and the genotype at known variant positions.

Coverage: a reference position counts as analysed when at least one trace has
a base there with a quality value of at least 20 (Phred), the usual threshold
for reporting Sanger sequence. The result is given as c. ranges, as the share
of the coding bases, per coding exon, and as a sentence for a report
("c.673-62 to c.782+60 analysed; no variant detected").

Known variants: for variants named in c. notation (for example the familial
variant c.743G>A), the genotype is read at exactly that position, so that a
"not present" result is reported explicitly and not only by the absence of a
variant call.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

from .symbols import GAP

GOOD_QUALITY = 20
IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT", "K": "GT", "M": "AC", "S": "CG", "W": "AT",
         "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT"}
_POSITION = r"[-*]?\d+(?:[+-]\d+)?"
_SNV = re.compile(rf"^c\.({_POSITION})([ACGT])>([ACGT])$")
_OTHER = re.compile(rf"^c\.({_POSITION})(?:_({_POSITION}))?(del|dup|ins|delins|inv)([ACGTN0-9]*)$")


def _good(char: str, quality: int, has_quality: bool) -> bool:
    return char not in (GAP, "", " ") and (quality >= GOOD_QUALITY or not has_quality)


def _has_quality(trace) -> bool:
    return trace is not None and any(q > 0 for q in trace.q_calls)


# ----------------------------------------------------------------------------- coverage

@dataclass
class Segment:
    label: str              # "Exon 7" or "Coding part 3"
    first: str              # c. position of the first coding base of the part
    last: str
    total: int
    analysed: int
    both: int


@dataclass
class Coverage:
    ranges: list[tuple[str, str, int]] = field(default_factory=list)   # analysed runs: (first c., last c., length)
    both_ranges: list[tuple[str, str, int]] = field(default_factory=list)
    analysed: int = 0             # reference positions analysed
    coding_total: int = 0         # coding bases of the whole reference
    coding_analysed: int = 0
    coding_both: int = 0
    segments: list[Segment] = field(default_factory=list)   # coding parts touched by the analysed region
    variants: int = 0
    weak: int = 0                 # single weak bases (below Q20) inside the analysed stretches

    @property
    def statement(self) -> str:
        if not self.ranges:
            return "No part of the reference was read with good quality."
        regions = ", ".join(f"{a} to {b}" for a, b, _ in self.ranges)
        weak = (f"; {self.weak} single base{'s' if self.weak != 1 else ''} inside below Q{GOOD_QUALITY}"
                if self.weak else "")
        text = f"Analysed with good quality (Q{GOOD_QUALITY} or higher): {regions} ({self.analysed:,} bases{weak})."
        if self.coding_total:
            text += (f" Coding bases analysed: {self.coding_analysed:,} of {self.coding_total:,} in the transcript "
                     f"({100 * self.coding_analysed / self.coding_total:.0f}%).")
        if self.both_ranges and self.both_ranges != self.ranges:
            text += " Read on both strands: " + ", ".join(f"{a} to {b}" for a, b, _ in self.both_ranges) + "."
        if self.variants == 0:
            text += " No variant was detected in the analysed region."
        else:
            text += f" {self.variants} variant{'s were' if self.variants != 1 else ' was'} detected in it."
        return text


BRIDGE = 5  # up to this many weak bases inside a well-read stretch do not split it


def _deletions_read(points: list, chars: list[str], flags: list[bool]) -> list[bool]:
    """A deletion seen in a read is a result, not a gap in the data: count its positions as analysed when the read
    is good on both sides of it."""
    out = list(flags)
    k = 0
    while k < len(points):
        if chars[k] != GAP:
            k += 1
            continue
        end = k
        while end < len(points) and chars[end] == GAP:
            end += 1
        if k > 0 and end < len(points) and flags[k - 1] and flags[end]:
            for j in range(k, end):
                out[j] = True
        k = end
    return out


def _runs(points: list, flags: list[bool], bridge: int = BRIDGE) -> tuple[list[tuple[str, str, int]], int]:
    """Analysed stretches as (first c., last c., length), joining stretches separated by at most `bridge` weak
    positions; also the number of weak positions joined in this way."""
    runs, weak = [], 0
    start = last = None
    gap = 0
    for point, ok in zip(points, flags):
        if ok:
            if start is not None and gap and point.g_index - last.g_index - 1 <= bridge:
                weak += point.g_index - last.g_index - 1
            elif start is not None and (gap or point.g_index != last.g_index + 1):
                runs.append((start.c_index, last.c_index, last.g_index - start.g_index + 1))
                start = None
            if start is None:
                start = point
            last = point
            gap = 0
        elif start is not None:
            gap += 1
    if start is not None:
        runs.append((start.c_index, last.c_index, last.g_index - start.g_index + 1))
    return runs, weak


def coverage(result) -> Coverage:
    """Analysed region of a result; see the module description."""
    points = [p for p in result.aligned_points if p.ref_char != GAP]
    fwd_q, rev_q = _has_quality(result.fwd_trace), _has_quality(result.rev_trace)
    fwd = [result.fwd_trace is not None and _good(p.fwd_char, p.fwd_quality, fwd_q) for p in points]
    rev = [result.rev_trace is not None and _good(p.rev_char, p.rev_quality, rev_q) for p in points]
    if result.fwd_trace is not None:
        fwd = _deletions_read(points, [p.fwd_char for p in points], fwd)
    if result.rev_trace is not None:
        rev = _deletions_read(points, [p.rev_char for p in points], rev)
    either = [a or b for a, b in zip(fwd, rev)]
    both = [a and b for a, b in zip(fwd, rev)]
    ranges, weak = _runs(points, either)
    out = Coverage(ranges=ranges, analysed=sum(either), variants=len(result.variants), weak=weak)
    if result.fwd_trace is not None and result.rev_trace is not None:
        out.both_ranges = _runs(points, both)[0]
    reference = result.reference
    if reference.cdna_start and reference.cdna_end:
        by_g = {p.g_index: (a, b) for p, a, b in zip(points, either, both)}
        structure = _structure(reference)
        for number, (start, end) in enumerate(zip(reference.cdna_start, reference.cdna_end), 1):
            total = end - start + 1
            analysed = sum(1 for g in range(start, end + 1) if by_g.get(g, (False, False))[0])
            on_both = sum(1 for g in range(start, end + 1) if by_g.get(g, (False, False))[1])
            out.coding_total += total
            out.coding_analysed += analysed
            out.coding_both += on_both
            if analysed:
                first = _c_of(points, start)
                last = _c_of(points, end)
                label = _exon_label(first, structure) or f"Coding part {number}"
                out.segments.append(Segment(label, first or f"g.{start}", last or f"g.{end}", total, analysed, on_both))
    return out


def _c_of(points, g_index: int) -> str:
    for p in points:
        if p.g_index == g_index:
            return p.c_index
    return ""


def _structure(reference):
    match = re.match(r"^(N[MR]_\d+\.\d+)\(", reference.name)
    if not match:
        return None
    try:
        from .exons import transcript_structure

        return transcript_structure(match.group(1))
    except Exception:
        return None


def _exon_label(c_index: str, structure) -> str:
    if not c_index or structure is None:
        return ""
    from .exons import locate

    return locate(c_index, structure)


# ----------------------------------------------------------------------------- known variants

PRESENT_HET, PRESENT_HOM, ABSENT, OTHER, NOT_COVERED, CHECK, INVALID = (
    "heterozygous", "homozygous", "absent", "other", "not covered", "check", "invalid")
LABELS = {PRESENT_HET: "Heterozygous", PRESENT_HOM: "Homozygous", ABSENT: "Not present",
          OTHER: "A different change", NOT_COVERED: "Not covered", CHECK: "Check the traces", INVALID: "Not understood"}


@dataclass
class KnownCall:
    variant: str          # as entered, normalised ("c.743G>A")
    status: str           # one of the constants above
    detail: str = ""      # what was seen, in words
    forward: str = ""     # base(s) read in each trace at the position (SNVs)
    reverse: str = ""
    quality: int | None = None

    @property
    def label(self) -> str:
        return LABELS[self.status]


def normalise(text: str) -> str:
    """'NM_000546.5(TP53):c.743G>A' or '743G>A' -> 'c.743G>A'."""
    text = text.strip().replace(" ", "")
    text = re.sub(r"^.*:(?=c\.)", "", text)
    if not text.startswith("c.") and re.match(r"^[-*]?\d", text):
        text = "c." + text
    return text.replace("&gt;", ">")


def parse_list(text: str) -> list[str]:
    """Variant names from a text box: one per line, or separated by commas or semicolons."""
    return [normalise(part) for part in re.split(r"[\n,;]+", text or "") if part.strip()]


def _alleles(char: str) -> set[str]:
    return set(IUPAC.get(char.upper(), ""))


def check_known(result, variants: list[str]) -> list[KnownCall]:
    """Genotype of each named variant in a result."""
    points = [p for p in result.aligned_points if p.ref_char != GAP]
    by_c = {}
    for p in points:
        by_c.setdefault(p.c_index, p)
    fwd_q, rev_q = _has_quality(result.fwd_trace), _has_quality(result.rev_trace)
    detected = {}
    for v in result.variants:
        detected[v.hgvs] = v
        for expression in re.split(r"[;,]", v.equivalent_expressions or ""):
            if expression.strip():
                detected.setdefault(expression.strip(), v)
    calls = []
    for name in variants:
        snv = _SNV.match(name)
        other = _OTHER.match(name)
        if not snv and not other:
            calls.append(KnownCall(name, INVALID, "Write the variant in c. notation, for example c.743G>A or "
                                                  "c.357_368del."))
            continue
        if snv:
            calls.append(_check_snv(name, snv, by_c, result, fwd_q, rev_q, detected))
            continue
        found = detected.get(name)
        first, last = other.group(1), other.group(2) or other.group(1)
        covered = all(_covered(by_c.get("c." + position), result, fwd_q, rev_q) for position in (first, last))
        if found is not None:
            zygosity = PRESENT_HET if found.zygosity == "hetero" else PRESENT_HOM
            calls.append(KnownCall(name, zygosity, f"Detected as {found.hgvs} ({found.detected_in.lower()})."))
        elif covered:
            calls.append(KnownCall(name, ABSENT, "The region is covered and this change was not detected. A "
                                                 "heterozygous insertion or deletion is found from the double peaks "
                                                 "after it; if it is expected, check the trimming and the traces."))
        else:
            calls.append(KnownCall(name, NOT_COVERED, "The position is not in the part read with good quality."))
    return calls


def _covered(point, result, fwd_q, rev_q) -> bool:
    if point is None:
        return False
    return (result.fwd_trace is not None and _good(point.fwd_char, point.fwd_quality, fwd_q)) or \
        (result.rev_trace is not None and _good(point.rev_char, point.rev_quality, rev_q))


def _check_snv(name, match, by_c, result, fwd_q, rev_q, detected) -> KnownCall:
    position, ref, alt = "c." + match.group(1), match.group(2), match.group(3)
    point = by_c.get(position)
    if point is None:
        return KnownCall(name, NOT_COVERED, f"{position} is outside the region aligned to the traces.")
    if point.ref_char.upper() != ref:
        return KnownCall(name, CHECK, f"The reference base at {position} is {point.ref_char.upper()}, not {ref}: "
                                      "check the variant name and the reference transcript.")
    reads = []
    for label, present, char, quality, has_q in (
        ("forward", result.fwd_trace is not None, point.fwd_char, point.fwd_quality, fwd_q),
        ("reverse", result.rev_trace is not None, point.rev_char, point.rev_quality, rev_q),
    ):
        if present and char not in (GAP, "", " "):
            reads.append((label, char.upper(), quality if has_q else None))
    if not reads:
        return KnownCall(name, NOT_COVERED, f"No trace has a base at {position}.")
    calls = []
    for label, char, quality in reads:
        alleles = _alleles(char)
        if alleles == {ref}:
            calls.append(ABSENT)
        elif alleles == {alt}:
            calls.append(PRESENT_HOM)
        elif alleles == {ref, alt}:
            calls.append(PRESENT_HET)
        else:
            calls.append(OTHER)
    seen = {label: char for label, char, _ in reads}
    qualities = [q for _, _, q in reads if q is not None]
    low = qualities and max(qualities) < GOOD_QUALITY
    call = KnownCall(name, calls[0], "", seen.get("forward", ""), seen.get("reverse", ""),
                     min(qualities) if qualities else None)
    words = {"A": "A", "C": "C", "G": "G", "T": "T"}
    described = "; ".join(f"{label}: {char}" + (f" ({'/'.join(sorted(_alleles(char)))})" if char not in words else "")
                          + (f", Q{q}" if q is not None else "") for label, char, q in reads)
    if len(set(calls)) > 1:
        call.status = CHECK
        call.detail = f"The traces disagree at {position} ({described})."
    elif low:
        call.status = CHECK
        call.detail = f"Low base quality at {position} ({described}): confirm in the trace."
    else:
        call.detail = f"Read at {position}: {described}."
        if call.status == OTHER:
            call.detail = f"At {position} the traces show something else than {ref} or {alt} ({described})."
    variant = detected.get(name)
    if variant is not None and call.status == ABSENT:
        call.status = CHECK
        call.detail += f" The variant caller reported {variant.hgvs}: check the trace."
    return call


# ----------------------------------------------------------------------------- several amplicons of one sample

def analysed_positions(result) -> set[int]:
    """Reference positions (1-based) analysed with good quality in a result."""
    fwd_q, rev_q = _has_quality(result.fwd_trace), _has_quality(result.rev_trace)
    return {p.g_index for p in result.aligned_points
            if p.ref_char != GAP and ((result.fwd_trace is not None and _good(p.fwd_char, p.fwd_quality, fwd_q))
                                      or (result.rev_trace is not None and _good(p.rev_char, p.rev_quality, rev_q)))}


def combined(reference, results: list) -> dict:
    """Coverage of the coding exons by several amplicons of one sample together.

    Returns {'coding_total', 'coding_analysed', 'exons': [(label, analysed, total)], 'missing': [labels of coding
    exons not analysed completely]}."""
    positions = set()
    for result in results:
        positions |= analysed_positions(result)
    out = {"coding_total": 0, "coding_analysed": 0, "exons": [], "missing": []}
    if not (reference.cdna_start and reference.cdna_end):
        out["analysed"] = len(positions)
        return out
    from .primers import targets

    for (label, start, end) in targets(reference):
        total = end - start + 1
        analysed = sum(1 for g in range(start, end + 1) if g in positions)
        out["coding_total"] += total
        out["coding_analysed"] += analysed
        out["exons"].append((label, analysed, total))
        if analysed < total:
            out["missing"].append(label.split(" (")[0] + ("" if analysed == 0 else f" ({total - analysed} bases)"))
    out["analysed"] = len(positions)
    return out
