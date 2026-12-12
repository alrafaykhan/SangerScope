"""Reports of organism identifications: a printable PDF per sample and one table for many samples."""

from __future__ import annotations

import csv
import io
from dataclasses import dataclass, field
from datetime import datetime

from . import COPYRIGHT, __version__
from .identify import MEANINGFUL_COVER, Identification, Query, aligned_bases, identity_text

LEVELS = {"species": "Species-level match", "genus": "Genus-level match", "low": "No close match",
          "none": "No match"}
_FILL = {"species": (223, 243, 228), "genus": (253, 240, 213), "low": (253, 224, 224), "none": (253, 224, 224)}


@dataclass
class Sample:
    """One sample to identify: its reads, the sequence searched and the result."""
    name: str
    files: list[str] = field(default_factory=list)
    query: Query | None = None
    result: Identification | None = None
    error: str = ""

    @property
    def status(self) -> str:
        if self.error:
            return "Could not be identified"
        if self.result is None:
            return "Not searched"
        level = LEVELS.get(self.result.level, self.result.level)
        if self.query and self.query.possibly_mixed:
            return f"Check: possibly mixed sample ({level.lower()})"
        return level


COLUMNS = ["sample", "result", "best_match", "identity", "query_cover", "accession", "cannot_be_told_apart",
           "genus_summary", "group", "sequence_searched", "warnings", "database", "files"]


def rows(samples: list[Sample]) -> list[dict]:
    out = []
    for s in samples:
        r = s.result
        top = _top(r)
        out.append({
            "sample": s.name,
            "result": s.error or s.status,
            "best_match": top.species if top else "",
            "identity": f"{top.identity:.1f}" if top else "",
            "query_cover": f"{top.coverage:.0f}" if top else "",
            "accession": top.accession if top else "",
            "cannot_be_told_apart": "; ".join(r.close) if r else "",
            "genus_summary": r.genus_summary if r else "",
            "group": r.group if r else "",
            "sequence_searched": s.query.description if s.query else "",
            "warnings": " ".join(s.query.notes) if s.query else "",
            "database": (r.database + (f" ({r.database_info})" if r.database_info else "")) if r else "",
            "files": ", ".join(s.files),
        })
    return out


def to_tsv(samples: list[Sample]) -> str:
    out = io.StringIO()
    writer = csv.DictWriter(out, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows(samples))
    return out.getvalue()


def _top(result: Identification | None):
    if not result or not result.hits:
        return None
    usable = [h for h in result.hits if h.coverage >= 50]
    if not usable:  # only short chance matches: there is no best match to report
        return None
    return max(usable, key=lambda h: (h.identity * h.coverage, h.bit_score))


def to_pdf(sample: Sample, analyst: str = "") -> bytes:
    """Printable identification report of one sample."""
    from fpdf import FPDF

    from .export import _latin

    result, query = sample.result, sample.query
    pdf = FPDF(orientation="P", unit="mm", format="A4")
    pdf.set_auto_page_break(True, margin=14)
    pdf.set_margins(15, 14, 15)
    pdf.add_page()
    width = pdf.w - 30

    from .labsettings import pdf_header, pdf_signoff

    pdf_header(pdf, "SangerScope identification report")
    details = [
        ("Sample", sample.name), ("Analyst", analyst), ("Trace files", ", ".join(sample.files)),
        ("Sequence searched", query.description if query else ""),
    ]
    if query:
        for read in query.reads:
            quality = f"average quality Q{read.mean_quality:.0f}, " if read.mean_quality is not None else ""
            details.append((f"{read.label} read", f"{len(read.sequence)} bases, {quality}"
                                                  f"{read.mixed:.0%} of bases with a second peak"))
    if result:
        details.append(("Database", result.database))
        details.append(("Reference sequences", result.database_info or "NCBI BLAST, searched at NCBI"))
        if result.url:
            details.append(("NCBI BLAST result", result.url))
    details += [("Software", f"SangerScope {__version__}"), ("Date", datetime.now().strftime("%Y-%m-%d %H:%M"))]
    for label, value in details:
        if not value:
            continue
        pdf.set_font("Helvetica", "B", 9)
        pdf.cell(42, 5, _latin(label))
        pdf.set_font("Helvetica", "", 9)
        pdf.multi_cell(width - 42, 5, _latin(value), new_x="LMARGIN", new_y="NEXT")
    pdf.ln(2)

    for note in (query.notes if query else []):
        pdf.set_fill_color(255, 246, 214)
        pdf.multi_cell(width, 5, _latin(note), fill=True, new_x="LMARGIN", new_y="NEXT")
        pdf.ln(1)

    pdf.set_font("Helvetica", "B", 12)
    pdf.cell(0, 8, "Result", new_x="LMARGIN", new_y="NEXT")
    if sample.error or result is None:
        pdf.set_font("Helvetica", "", 10)
        pdf.multi_cell(width, 5, _latin(sample.error or "Not searched."), new_x="LMARGIN", new_y="NEXT")
    else:
        pdf.set_fill_color(*_FILL.get(result.level, (240, 240, 240)))
        pdf.set_font("Helvetica", "B", 10)
        if query and query.possibly_mixed:
            pdf.set_fill_color(*_FILL["genus"])
        pdf.multi_cell(width, 6, _latin(f"{sample.status}: {result.summary}"), fill=True,
                       new_x="LMARGIN", new_y="NEXT")
        pdf.set_font("Helvetica", "", 9)
        if result.genus_summary:
            pdf.multi_cell(width, 5, _latin(result.genus_summary), new_x="LMARGIN", new_y="NEXT")
        if result.group:
            pdf.ln(1)
            pdf.set_fill_color(255, 246, 214)
            pdf.multi_cell(width, 5, _latin(f"Known group: {result.group}. {result.group_advice}"), fill=True,
                           new_x="LMARGIN", new_y="NEXT")
        pdf.ln(2)
        if result.hits:
            pdf.set_font("Helvetica", "B", 8.5)
            if result.level == "none":
                pdf.set_font("Helvetica", "B", 9)
                pdf.multi_cell(width, 5, "Short chance matches only - not an identification:", new_x="LMARGIN",
                               new_y="NEXT")
            columns = [("Organism", 62), ("Identity", 16), ("Cover", 13), ("Aligned", 20), ("Accession", 24),
                       ("Description", width - 135)]
            for title, w in columns:
                pdf.cell(w, 5.5, title, border="B")
            pdf.ln()
            pdf.set_font("Helvetica", "", 8)
            for hit in result.hits[:15]:
                values = [hit.species, identity_text(hit), f"{hit.coverage:.0f}%",
                          aligned_bases(hit, result.query_length), hit.accession, hit.title]
                for (title, w), value in zip(columns, values):
                    text = _latin(value)
                    while pdf.get_string_width(text) > w - 1 and len(text) > 3:
                        text = text[:-4] + "..."
                    pdf.cell(w, 4.8, text)
                pdf.ln()
    if query:
        pdf.ln(3)
        pdf.set_font("Helvetica", "B", 10)
        pdf.cell(0, 6, f"Sequence searched ({len(query.sequence)} bases)", new_x="LMARGIN", new_y="NEXT")
        pdf.set_font("Courier", "", 7.5)
        for start in range(0, len(query.sequence), 100):
            pdf.cell(0, 3.4, f"{start + 1:>5} {query.sequence[start:start + 100]}", new_x="LMARGIN", new_y="NEXT")
    pdf.ln(3)
    pdf.set_font("Helvetica", "", 7.5)
    pdf.multi_cell(
        width, 3.8,
        "Identity: percentage of identical bases in the alignment of the read with the reference sequence, over the "
        f"aligned part only; shown only when the alignment covers at least {MEANINGFUL_COVER}% of the read (shorter, chance "
        "matches show '-'). Cover: part of the read in that alignment. For 16S rRNA, the common rule of thumb (CLSI MM18) is at least 99% "
        "identity for a species and at least 97% for a genus. Closely related species can share the same sequence of "
        "the gene sequenced, and a single gene rarely separates strains. The result is a guide and requires "
        "interpretation by a qualified expert, with the phenotype and, where needed, further tests. " + COPYRIGHT,
        new_x="LMARGIN", new_y="NEXT",
    )
    pdf_signoff(pdf)
    return bytes(pdf.output())
