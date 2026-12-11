"""The laboratory's own report layout and preferences, kept in the SangerScope folder of the user.

Settings: laboratory name and address, a logo, the report title, a note under
the header (for example the accreditation number), a footer note, the
sign-off lines printed at the end of every report ("Analysed by", "Approved
by"), and whether finished analyses are kept in the history.
"""

from __future__ import annotations

import json
import os
from pathlib import Path

DEFAULTS = {
    "lab_name": "",
    "address": "",
    "report_title": "",
    "header_note": "",
    "footer_note": "",
    "signatures": "Analysed by\nReviewed and approved by",
    "show_signatures": False,
    "keep_history": True,
}
LOGO_NAMES = ("lab_logo.png", "lab_logo.jpg")


def home_dir() -> Path:
    """$SANGERSCOPE_HOME or ~/.sangerscope."""
    home = os.environ.get("SANGERSCOPE_HOME")
    return Path(home) if home else Path.home() / ".sangerscope"


def _path() -> Path:
    return home_dir() / "lab_settings.json"


def load() -> dict:
    try:
        stored = json.loads(_path().read_text(encoding="utf-8"))
    except (OSError, ValueError):
        stored = {}
    return {**DEFAULTS, **{k: v for k, v in stored.items() if k in DEFAULTS}}


def save(settings: dict) -> None:
    home_dir().mkdir(parents=True, exist_ok=True)
    clean = {k: settings.get(k, v) for k, v in DEFAULTS.items()}
    _path().write_text(json.dumps(clean, indent=2), encoding="utf-8")


def logo_path() -> Path | None:
    for name in LOGO_NAMES:
        path = home_dir() / name
        if path.is_file():
            return path
    return None


def save_logo(data: bytes | None, filename: str = "") -> None:
    """Store a PNG or JPEG logo (None removes it)."""
    for name in LOGO_NAMES:
        (home_dir() / name).unlink(missing_ok=True)
    if data:
        home_dir().mkdir(parents=True, exist_ok=True)
        ext = "jpg" if filename.lower().endswith((".jpg", ".jpeg")) or data[:3] == b"\xff\xd8\xff" else "png"
        (home_dir() / f"lab_logo.{ext}").write_bytes(data)


# ----------------------------------------------------------------------------- PDF parts

def pdf_header(pdf, default_title: str) -> None:
    """Laboratory name, address and logo, then the report title, at the top of the first page."""
    from .export import _latin

    settings = load()
    width = pdf.w - pdf.l_margin - pdf.r_margin
    top = pdf.get_y()
    logo = logo_path()
    logo_height = 0
    if logo:
        try:
            info = pdf.image(str(logo), x=pdf.w - pdf.r_margin - 40, y=top, w=0, h=16, keep_aspect_ratio=True)
            logo_height = 16 if info is not None else 0
        except Exception:
            logo_height = 0
    text_width = width - (44 if logo_height else 0)
    if settings["lab_name"]:
        pdf.set_font("Helvetica", "B", 11)
        pdf.multi_cell(text_width, 5.5, _latin(settings["lab_name"]), new_x="LMARGIN", new_y="NEXT")
    if settings["address"]:
        pdf.set_font("Helvetica", "", 8.5)
        pdf.multi_cell(text_width, 4.2, _latin(settings["address"]), new_x="LMARGIN", new_y="NEXT")
    if settings["lab_name"] or settings["address"] or logo_height:
        pdf.set_y(max(pdf.get_y(), top + logo_height) + 2)
        pdf.set_draw_color(180, 180, 180)
        pdf.line(pdf.l_margin, pdf.get_y(), pdf.w - pdf.r_margin, pdf.get_y())
        pdf.set_draw_color(0, 0, 0)
        pdf.ln(3)
    pdf.set_font("Helvetica", "B", 16)
    pdf.cell(0, 9, _latin(settings["report_title"] or default_title), new_x="LMARGIN", new_y="NEXT")
    if settings["header_note"]:
        pdf.set_font("Helvetica", "", 8.5)
        pdf.multi_cell(width, 4.2, _latin(settings["header_note"]), new_x="LMARGIN", new_y="NEXT")
        pdf.ln(1)


def pdf_signoff(pdf) -> None:
    """Sign-off lines and the laboratory's footer note, at the end of a report."""
    from .export import _latin

    settings = load()
    width = pdf.w - pdf.l_margin - pdf.r_margin
    lines = [s.strip() for s in settings["signatures"].splitlines() if s.strip()] if settings["show_signatures"] else []
    if lines:
        if pdf.get_y() > pdf.h - 20 - 14 * len(lines):
            pdf.add_page()
        pdf.ln(4)
        for label in lines:
            pdf.set_font("Helvetica", "", 9)
            pdf.cell(55, 10, _latin(label))
            y = pdf.get_y() + 8
            pdf.set_draw_color(120, 120, 120)
            pdf.line(pdf.l_margin + 55, y, pdf.l_margin + 125, y)
            pdf.line(pdf.l_margin + 135, y, pdf.l_margin + width, y)
            pdf.set_draw_color(0, 0, 0)
            pdf.set_font("Helvetica", "", 6.5)
            pdf.set_xy(pdf.l_margin + 55, y + 0.5)
            pdf.cell(70, 3, "Name, signature")
            pdf.set_xy(pdf.l_margin + 135, y + 0.5)
            pdf.cell(width - 135, 3, "Date", new_x="LMARGIN", new_y="NEXT")
            pdf.ln(3)
    if settings["footer_note"]:
        pdf.ln(2)
        pdf.set_font("Helvetica", "I", 7.5)
        pdf.multi_cell(width, 3.8, _latin(settings["footer_note"]), new_x="LMARGIN", new_y="NEXT")
