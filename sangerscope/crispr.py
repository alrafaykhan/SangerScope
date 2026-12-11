"""CRISPR editing efficiency from Sanger traces, by decomposition of the edited trace (the TIDE method).

A cell population edited with a guide RNA contains the unchanged sequence and
a mixture of small insertions and deletions at the cut site. After the cut,
the trace of the edited sample is therefore a sum of copies of the control
(unedited) trace, each shifted by one indel size. With the relative peak
heights of both traces, the share of each indel size is found by
non-negative least squares (Brinkman et al., Nucleic Acids Research 2014,
"Easy quantitative assessment of genome editing by sequence trace
decomposition").

Steps: the guide is found in the control sequence (either strand) and the cut
site placed 3 bases before the PAM (SpCas9; adjustable); the edited trace is
aligned to the control before the cut; the decomposition window starts a few
bases after the cut; the fit quality is given as R squared.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

BASES = "ACGT"
_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


class CrisprError(ValueError):
    """The analysis could not be done; the message is meant for the user."""


@dataclass
class Settings:
    cut_offset: int = 17        # cut after this many bases of the guide (SpCas9: 3 bases before the PAM)
    max_indel: int = 10
    window_start: int = 5       # bases after the cut where the decomposition window starts
    window_length: int = 100
    alignment_length: int = 100  # bases before the cut used to align the edited trace


@dataclass
class Result:
    guide: str
    strand: int                  # 1: guide on the forward strand of the control read, -1: reverse
    cut: int                     # number of control bases before the cut
    shift: int                   # edited base index = control base index + shift
    window: tuple[int, int]      # control bases (0-based, end exclusive) used for the decomposition
    sizes: list[int]
    fractions: list[float]       # share of each indel size (sums to 1)
    r_squared: float
    efficiency: float            # share of all indels (1 - share of size 0)
    inserted_base: str = ""      # most likely base of a +1 insertion
    aberrant_control: list[float] = field(default_factory=list)
    aberrant_edited: list[float] = field(default_factory=list)
    aberrant_start: int = 0      # control base (0-based) of the first value of the aberrant-signal lists
    notes: list[str] = field(default_factory=list)

    @property
    def components(self) -> list[tuple[int, float]]:
        """(indel size, share) of the sizes with at least 1%, largest share first."""
        return sorted(((s, f) for s, f in zip(self.sizes, self.fractions) if f >= 0.01), key=lambda x: -x[1])


def nnls(a: np.ndarray, b: np.ndarray, iterations: int = 500) -> np.ndarray:
    """Non-negative least squares (Lawson and Hanson): x >= 0 minimising |a x - b|."""
    n = a.shape[1]
    x = np.zeros(n)
    passive = np.zeros(n, dtype=bool)
    w = a.T @ (b - a @ x)
    for _ in range(iterations):
        if passive.all() or w[~passive].max(initial=-np.inf) <= 1e-10:
            break
        j = int(np.argmax(np.where(passive, -np.inf, w)))
        passive[j] = True
        while True:
            z = np.zeros(n)
            z[passive] = np.linalg.lstsq(a[:, passive], b, rcond=None)[0]
            if (z[passive] > 0).all():
                x = z
                break
            mask = passive & (z <= 0)
            alpha = np.min(x[mask] / (x[mask] - z[mask]))
            x = x + alpha * (z - x)
            passive &= x > 1e-12
        w = a.T @ (b - a @ x)
    return x


def _peaks(trace) -> np.ndarray:
    """Relative heights of the four channels at every called base (rows sum to 1)."""
    heights = np.array([[trace.channel(b)[p] if 0 <= p < trace.trace_length else 0 for b in BASES]
                        for p in trace.base_calls], dtype=float)
    heights = np.clip(heights, 0, None)
    total = heights.sum(axis=1, keepdims=True)
    total[total == 0] = 1
    return heights / total


def find_guide(sequence: str, guide: str) -> tuple[int, int, int]:
    """(start, strand, mismatches) of the best match of the guide in a sequence (forward or reverse complement)."""
    best = (-1, 0, len(guide) + 1)
    for strand, probe in ((1, guide), (-1, guide.translate(_COMPLEMENT)[::-1])):
        for start in range(0, len(sequence) - len(probe) + 1):
            window = sequence[start : start + len(probe)]
            mismatches = sum(a != b for a, b in zip(window, probe))
            if mismatches < best[2]:
                best = (start, strand, mismatches)
                if mismatches == 0:
                    return best
    return best


def _kept(trace) -> tuple[int, int]:
    first, last = trace.kept_bases(*trace.suggested_trim())
    if first == 0:
        return 0, trace.sequence_length
    return first - 1, last


def analyse(control, edited, guide: str, settings: Settings | None = None) -> Result:
    """Decompose the edited trace; `control` and `edited` are Trace objects of the same strand."""
    settings = settings or Settings()
    guide = "".join(c for c in guide.upper() if c in "ACGTU").replace("U", "T")
    if len(guide) < 15:
        raise CrisprError("Enter the guide sequence (protospacer, usually 20 bases, without the PAM).")
    control_seq = control.sequence.upper()
    start, strand, mismatches = find_guide(control_seq, guide)
    if start < 0 or mismatches > 2:
        raise CrisprError("The guide sequence was not found in the control trace (on either strand). Check the guide "
                          "and that the control read covers the target site.")
    cut = start + settings.cut_offset if strand == 1 else start + len(guide) - settings.cut_offset
    notes = []
    if mismatches:
        notes.append(f"The guide matches the control read with {mismatches} mismatch(es).")

    # align the edited read to the control before the cut
    c_first, c_last = _kept(control)
    e_first, e_last = _kept(edited)
    left = max(c_first, cut - settings.alignment_length)
    if cut - left < 30:
        raise CrisprError("The control read has fewer than 30 good bases before the cut site; the site is too close to "
                          "the start of the read. Use a primer further away from the cut.")
    from Bio.Align import PairwiseAligner

    aligner = PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score, aligner.mismatch_score = 2, -3
    aligner.open_gap_score, aligner.extend_gap_score = -5, -2
    edited_seq = edited.sequence.upper()
    alignment = aligner.align(edited_seq, control_seq[left:cut])[0]
    edited_blocks, control_blocks = alignment.aligned
    if alignment.score < 1.2 * (cut - left):
        raise CrisprError("The edited trace does not match the control before the cut site. Both reads must come from "
                          "the same PCR product and primer.")
    shift = int(edited_blocks[-1][1]) - (left + int(control_blocks[-1][1]))

    w0 = cut + settings.window_start
    w1 = min(c_last, e_last - shift, w0 + settings.window_length) - settings.max_indel
    if w1 - w0 < 40:
        raise CrisprError("Too few good bases after the cut site for the decomposition (at least 40 are needed). Use "
                          "reads that extend further past the cut.")
    c_peaks, e_peaks = _peaks(control), _peaks(edited)
    sizes = list(range(-settings.max_indel, settings.max_indel + 1))
    window = range(w0, w1)
    columns = []
    for size in sizes:
        rows = []
        for j in window:
            source = j - size
            rows.append(c_peaks[source] if 0 <= source < len(c_peaks) and (size <= 0 or source >= cut)
                        else np.full(4, 0.25))
        columns.append(np.concatenate(rows))
    a = np.stack(columns, axis=1)
    b = np.concatenate([e_peaks[j + shift] for j in window])
    x = nnls(a, b)
    fitted = a @ x
    total = ((b - b.mean()) ** 2).sum()
    r_squared = float(1 - ((b - fitted) ** 2).sum() / total) if total else 0.0
    fractions = (x / x.sum()).tolist() if x.sum() > 0 else [0.0] * len(sizes)
    efficiency = 1 - fractions[sizes.index(0)]

    inserted = ""
    plus_one = fractions[sizes.index(1)]
    if plus_one >= 0.05 and 0 <= cut + shift < len(e_peaks):
        residual = e_peaks[cut + shift].copy()
        for size, share in zip(sizes, fractions):
            if size != 1 and 0 <= cut - size < len(c_peaks):
                residual -= share * c_peaks[cut - size]
        inserted = BASES[int(np.argmax(residual))]

    aberrant_c, aberrant_e = [], []
    for j in range(c_first, min(c_last, e_last - shift)):
        base = control_seq[j] if j < len(control_seq) else "N"
        k = BASES.find(base)
        if k < 0:
            aberrant_c.append(float("nan"))
            aberrant_e.append(float("nan"))
            continue
        aberrant_c.append(float(1 - c_peaks[j][k]))
        aberrant_e.append(float(1 - e_peaks[j + shift][k]) if 0 <= j + shift < len(e_peaks) else float("nan"))
    if r_squared < 0.9:
        notes.append(f"The decomposition explains only {r_squared:.0%} of the signal (R² {r_squared:.2f}); the result is "
                     "unreliable. Possible causes: poor trace quality, larger deletions than the range searched, or "
                     "a different cut site.")
    return Result(guide, strand, cut, shift, (w0, w1), sizes, fractions, r_squared, efficiency, inserted,
                  aberrant_c, aberrant_e, c_first, notes)


def size_label(size: int) -> str:
    return "unchanged (0)" if size == 0 else (f"+{size} insertion" if size > 0 else f"{size} deletion")


def to_tsv(rows: list[tuple[str, Result | None, str]]) -> str:
    """One line per edited sample: name, efficiency, R², the indel shares."""
    sizes = list(range(-10, 11))
    header = ["sample", "editing_efficiency", "r_squared", "plus1_inserted_base", "error"] + [f"indel_{s:+d}" for s in sizes]
    lines = ["\t".join(header)]
    for name, result, error in rows:
        if result is None:
            lines.append("\t".join([name, "", "", "", error] + [""] * len(sizes)))
            continue
        shares = dict(zip(result.sizes, result.fractions))
        lines.append("\t".join([name, f"{100 * result.efficiency:.1f}", f"{result.r_squared:.3f}", result.inserted_base, ""]
                               + [f"{100 * shares.get(s, 0):.1f}" if s in shares else "" for s in sizes]))
    return "\n".join(lines) + "\n"


def to_pdf(name: str, control_name: str, result: Result, analyst: str = "") -> bytes:
    """Printable report of one edited sample."""
    from datetime import datetime

    from fpdf import FPDF

    from . import COPYRIGHT, __version__
    from .export import _latin
    from .labsettings import pdf_header, pdf_signoff

    pdf = FPDF(orientation="P", unit="mm", format="A4")
    pdf.set_auto_page_break(True, margin=14)
    pdf.set_margins(15, 14, 15)
    pdf.add_page()
    width = pdf.w - 30
    pdf_header(pdf, "SangerScope CRISPR editing report")
    details = [("Edited sample", name), ("Control (unedited)", control_name), ("Analyst", analyst),
               ("Guide", f"{result.guide} ({'forward' if result.strand == 1 else 'reverse'} strand of the read)"),
               ("Cut site", f"after base {result.cut} of the control read"),
               ("Decomposition window", f"bases {result.window[0] + 1} to {result.window[1]} of the control read"),
               ("Software", f"SangerScope {__version__}"), ("Date", datetime.now().strftime("%Y-%m-%d %H:%M"))]
    for label, value in details:
        if value:
            pdf.set_font("Helvetica", "B", 9)
            pdf.cell(45, 5, _latin(label))
            pdf.set_font("Helvetica", "", 9)
            pdf.multi_cell(width - 45, 5, _latin(value), new_x="LMARGIN", new_y="NEXT")
    pdf.ln(2)
    for note in result.notes:
        pdf.set_fill_color(255, 246, 214)
        pdf.multi_cell(width, 5, _latin(note), fill=True, new_x="LMARGIN", new_y="NEXT")
        pdf.ln(1)
    pdf.set_font("Helvetica", "B", 13)
    pdf.cell(0, 8, _latin(f"Editing efficiency {100 * result.efficiency:.1f}%   (R² {result.r_squared:.2f})"),
             new_x="LMARGIN", new_y="NEXT")
    if result.inserted_base:
        pdf.set_font("Helvetica", "", 9)
        pdf.cell(0, 5, f"Most likely inserted base of the +1 insertion: {result.inserted_base}", new_x="LMARGIN", new_y="NEXT")
    # bar chart of the indel spectrum
    pdf.ln(3)
    top = pdf.get_y()
    chart_h = 45
    bar_w = width / len(result.sizes)
    peak = max(result.fractions) or 1
    pdf.set_draw_color(200, 200, 200)
    pdf.line(15, top + chart_h, 15 + width, top + chart_h)
    for k, (size, share) in enumerate(zip(result.sizes, result.fractions)):
        h = chart_h * share / peak
        pdf.set_fill_color(*((100, 116, 139) if size == 0 else (15, 118, 110)))
        pdf.rect(15 + k * bar_w + 0.6, top + chart_h - h, bar_w - 1.2, h, style="F")
        pdf.set_font("Helvetica", "", 6.5)
        pdf.set_xy(15 + k * bar_w, top + chart_h + 0.5)
        pdf.cell(bar_w, 3, f"{size:+d}" if size else "0", align="C")
        if share >= 0.01:
            pdf.set_xy(15 + k * bar_w, top + chart_h - h - 3.5)
            pdf.cell(bar_w, 3, f"{100 * share:.0f}%", align="C")
    pdf.set_y(top + chart_h + 6)
    pdf.set_font("Helvetica", "", 7.5)
    pdf.cell(0, 4, "Indel size (bases): negative = deletion, positive = insertion", new_x="LMARGIN", new_y="NEXT")
    pdf.ln(3)
    pdf.set_font("Helvetica", "B", 9)
    pdf.cell(60, 5.5, "Indel", border="B")
    pdf.cell(30, 5.5, "Share", border="B", new_x="LMARGIN", new_y="NEXT")
    pdf.set_font("Helvetica", "", 9)
    for size, share in result.components:
        pdf.cell(60, 5, size_label(size))
        pdf.cell(30, 5, f"{100 * share:.1f}%", new_x="LMARGIN", new_y="NEXT")
    pdf.ln(3)
    pdf.set_font("Helvetica", "", 7.5)
    pdf.multi_cell(width, 3.8, _latin(
        "Method: decomposition of the edited trace into shifted copies of the control trace by non-negative least "
        "squares (TIDE; Brinkman et al. 2014). Shares below 1% are not listed. Larger deletions than the range searched "
        "and rearrangements are not detected. " + COPYRIGHT), new_x="LMARGIN", new_y="NEXT")
    pdf_signoff(pdf)
    return bytes(pdf.output())
