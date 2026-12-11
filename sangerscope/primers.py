"""PCR and sequencing primers around an exon, a variant or any part of the reference (with Primer3).

Primers are placed far enough from the target (60 bases by default) that the
noisy start of a Sanger read does not fall on it, and the product is kept
between 350 and 900 bases so that one read in each direction covers it. A
target longer than one read can cover is split into overlapping amplicons.

The built-in human references keep only 300 intron bases on each side of an
exon (longer introns are shortened in the middle); primers and products are
therefore kept within the real sequence on either side of such a cut.
References downloaded from NCBI are complete. Common SNPs in primer sites are
not checked: check the chosen primers with a tool such as SNPCheck or the UCSC
In-Silico PCR before ordering.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

MARGIN = 60
PRODUCT = (350, 900)
MAX_TARGET = 650


class PrimerError(ValueError):
    """Primers could not be designed; the message is meant for the user."""


@dataclass
class Pair:
    target: str
    left: str
    right: str
    left_tm: float
    right_tm: float
    left_gc: float
    right_gc: float
    product: int
    left_start: int       # 1-based reference positions of the 5' ends
    right_start: int
    left_c: str
    right_c: str
    covers: str           # the target part covered, in c. notation
    penalty: float


def c_notation(reference, g: int) -> str:
    """c. position of a 1-based reference position, from the coding intervals of the reference."""
    starts, ends = reference.cdna_start or [], reference.cdna_end or []
    if not starts:
        return f"g.{g}"
    offset = 0
    for start, end in zip(starts, ends):
        if start <= g <= end:
            return f"c.{offset + g - start + 1}"
        offset += end - start + 1
    if g < starts[0]:
        return f"c.-{starts[0] - g}"
    if g > ends[-1]:
        return f"c.*{g - ends[-1]}"
    offset = 0
    for i, (start, end) in enumerate(zip(starts, ends)):
        offset += end - start + 1
        if end < g < starts[i + 1]:
            after, before = g - end, starts[i + 1] - g
            return f"c.{offset}+{after}" if after <= before else f"c.{offset + 1}-{before}"
    return f"g.{g}"


def _shortened(reference) -> bool:
    return bool(re.match(r"^N[MR]_\d+", reference.name))


def _cut_points(reference) -> list[int]:
    """Positions where a built-in reference joins the two kept ends of a shortened intron."""
    if not _shortened(reference) or not reference.cdna_start:
        return []
    return [end + 300 for end, start in zip(reference.cdna_end, reference.cdna_start[1:]) if start - end - 1 >= 600]


def targets(reference) -> list[tuple[str, int, int]]:
    """(label, first, last) of each coding exon of the reference (1-based positions)."""
    out = []
    structure = None
    match = re.match(r"^(N[MR]_\d+\.\d+)\(", reference.name)
    if match:
        try:
            from .exons import transcript_structure

            structure = transcript_structure(match.group(1))
        except Exception:
            structure = None
    for number, (start, end) in enumerate(zip(reference.cdna_start or [], reference.cdna_end or []), 1):
        label = ""
        if structure is not None:
            from .exons import locate

            label = locate(c_notation(reference, start), structure)
        label = label or f"Coding part {number}"
        out.append((f"{label} ({c_notation(reference, start)} to {c_notation(reference, end)})", start, end))
    return out


def _window(reference, first: int, last: int) -> tuple[int, int]:
    lo, hi = 1, len(reference.sequence)
    for cut in _cut_points(reference):
        if cut < first:
            lo = max(lo, cut + 1)
        elif cut > last:
            hi = min(hi, cut)
        else:
            raise PrimerError("The target crosses a shortened intron of the built-in reference. Design the primers "
                              "for each exon separately, or use a reference downloaded from NCBI.")
    return lo, hi


def design(reference, first: int, last: int, label: str = "", margin: int = MARGIN,
           product: tuple[int, int] = PRODUCT, count: int = 3) -> list[list[Pair]]:
    """Primer pairs for the target (1-based positions); one list of alternatives per amplicon."""
    try:
        import primer3
    except ImportError as ex:
        raise PrimerError("Primer design needs the primer3-py package (pip install primer3-py).") from ex
    if last < first:
        first, last = last, first
    parts = []
    length = last - first + 1
    if length > MAX_TARGET:
        pieces = -(-length // MAX_TARGET)
        size = -(-length // pieces)
        for k in range(pieces):
            a = first + k * size - (20 if k else 0)
            b = min(last, first + (k + 1) * size - 1 + (20 if k < pieces - 1 else 0))
            parts.append((a, b, f"{label} part {k + 1} of {pieces}".strip()))
    else:
        parts.append((first, last, label))
    out = []
    for a, b, name in parts:
        lo, hi = _window(reference, a, b)
        template = reference.sequence[lo - 1 : hi].upper()
        t_start = max(0, a - margin - lo)
        t_end = min(len(template), b + margin - lo + 1)
        if t_start == 0 or t_end >= len(template):
            raise PrimerError(f"There is not enough sequence around {name or 'the target'} for primers "
                              f"{margin} bases away from it.")
        smallest = max(product[0], t_end - t_start + 40)
        if smallest > product[1]:
            raise PrimerError("The target is too long for one amplicon.")
        result = primer3.bindings.design_primers(
            {"SEQUENCE_TEMPLATE": template, "SEQUENCE_TARGET": [t_start, t_end - t_start]},
            {"PRIMER_OPT_SIZE": 20, "PRIMER_MIN_SIZE": 18, "PRIMER_MAX_SIZE": 26,
             "PRIMER_OPT_TM": 60.0, "PRIMER_MIN_TM": 57.0, "PRIMER_MAX_TM": 63.0, "PRIMER_PAIR_MAX_DIFF_TM": 2.5,
             "PRIMER_MIN_GC": 30.0, "PRIMER_MAX_GC": 70.0, "PRIMER_MAX_POLY_X": 4, "PRIMER_GC_CLAMP": 1,
             "PRIMER_PRODUCT_SIZE_RANGE": [[smallest, product[1]]], "PRIMER_NUM_RETURN": count,
             "PRIMER_EXPLAIN_FLAG": 1},
        )
        pairs = []
        for k in range(result.get("PRIMER_PAIR_NUM_RETURNED", 0)):
            left_pos, left_len = result[f"PRIMER_LEFT_{k}"]
            right_pos, right_len = result[f"PRIMER_RIGHT_{k}"]
            left_start = lo + left_pos
            right_start = lo + right_pos
            pairs.append(Pair(
                name, result[f"PRIMER_LEFT_{k}_SEQUENCE"], result[f"PRIMER_RIGHT_{k}_SEQUENCE"],
                round(result[f"PRIMER_LEFT_{k}_TM"], 1), round(result[f"PRIMER_RIGHT_{k}_TM"], 1),
                round(result[f"PRIMER_LEFT_{k}_GC_PERCENT"], 0), round(result[f"PRIMER_RIGHT_{k}_GC_PERCENT"], 0),
                result[f"PRIMER_PAIR_{k}_PRODUCT_SIZE"], left_start, right_start,
                c_notation(reference, left_start), c_notation(reference, right_start),
                f"{c_notation(reference, a)} to {c_notation(reference, b)}", round(result[f"PRIMER_PAIR_{k}_PENALTY"], 2),
            ))
        if not pairs:
            why = result.get("PRIMER_PAIR_EXPLAIN") or result.get("PRIMER_LEFT_EXPLAIN") or ""
            raise PrimerError(f"Primer3 found no suitable pair for {name or 'the target'}" + (f" ({why})." if why else "."))
        out.append(pairs)
    return out


def to_tsv(amplicons: list[list[Pair]]) -> str:
    lines = ["target\tpair\tforward_primer\treverse_primer\tforward_tm\treverse_tm\tforward_gc\treverse_gc\t"
             "product_bp\tforward_5prime\treverse_5prime\tcovers"]
    for pairs in amplicons:
        for k, p in enumerate(pairs, 1):
            lines.append("\t".join(map(str, [p.target, k, p.left, p.right, p.left_tm, p.right_tm, p.left_gc, p.right_gc,
                                             p.product, p.left_c, p.right_c, p.covers])))
    return "\n".join(lines) + "\n"
