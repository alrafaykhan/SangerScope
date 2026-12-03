"""Exon and intron numbers of variants on human RefSeq transcripts.

The built-in references mark only the coding parts of the exons, so exons that
are wholly untranslated (TP53 exon 1, for example) cannot be seen in them. The
exon structure is therefore read once per transcript from its NCBI record.
"""

from __future__ import annotations

import re
from functools import lru_cache
from io import StringIO

_C_INDEX = re.compile(r"^c\.([-*]?)(\d+)(?:([+-])(\d+))?$")


@lru_cache(maxsize=64)
def transcript_structure(accession: str) -> tuple[tuple[tuple[int, int, int], ...], int, int] | None:
    """((exon number, mRNA start, mRNA end), ...), CDS start, CDS end; 1-based mRNA coordinates. None if unknown."""
    from Bio import SeqIO

    from .ncbi import NcbiError, _get

    try:
        text = _get("efetch.fcgi", db="nuccore", id=accession, rettype="gb", retmode="text")
        record = next(SeqIO.parse(StringIO(text), "genbank"))
    except (NcbiError, StopIteration, ValueError):
        return None
    exons = []
    cds = None
    for feature in record.features:
        if feature.type == "exon":
            number = feature.qualifiers.get("number", [None])[0]
            exons.append((int(feature.location.start) + 1, int(feature.location.end), number))
        elif feature.type == "CDS" and cds is None:
            cds = (int(feature.location.start) + 1, int(feature.location.end))
    if not exons or cds is None:
        return None
    exons.sort()
    numbered = tuple(
        (int(n) if n and str(n).isdigit() else i + 1, start, end) for i, (start, end, n) in enumerate(exons)
    )
    return numbered, cds[0], cds[1]


def locate(c_index: str, structure) -> str:
    """"Exon 5" or "Intron 4" for a c. position such as c.743, c.782+1, c.-29, c.*12 or c.-30-5."""
    match = _C_INDEX.match(c_index or "")
    if not match or structure is None:
        return ""
    exons, cds_start, cds_end = structure
    prefix, number, sign, offset = match.group(1), int(match.group(2)), match.group(3), match.group(4)
    if prefix == "-":
        position = cds_start - number
    elif prefix == "*":
        position = cds_end + number
    else:
        position = cds_start + number - 1
    for exon, start, end in exons:
        if start <= position <= end:
            if not sign:
                return f"Exon {exon}"
            # intron after this exon for +, before it for -
            return f"Intron {exon}" if sign == "+" else f"Intron {exon - 1}"
    return ""


def exon_intron(variant, accession: str) -> str:
    """Exon/intron label of a variant; for an indel spanning two regions, "Exon 7 – Intron 7"."""
    structure = transcript_structure(accession)
    first = locate(variant.c_index, structure)
    second = locate(getattr(variant, "c_index2", "") or "", structure)
    if second and second != first:
        return f"{first} – {second}" if first else second
    return first


def annotate(result) -> None:
    """Set variant.exon_intron for the variants of a result on a built-in human transcript."""
    import re

    match = re.match(r"^(N[MR]_\d+\.\d+)\(", result.reference.name)
    for v in result.variants:
        v.exon_intron = exon_intron(v, match.group(1)) if match else ""
