"""Browser interface (Streamlit). Start with:  sangerscope app"""

from __future__ import annotations

import hashlib
import html
import sys
from pathlib import Path

if __package__ in (None, ""):  # started by "streamlit run sangerscope/app.py"
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from sangerscope import COPYRIGHT, __version__
from sangerscope.analysis import (
    DEFAULT_DELINS_CUTOFF,
    DEFAULT_GAP_OPEN_PENALTY,
    DEFAULT_SECOND_PEAK_CUTOFF,
    DEFAULT_TRIM_WITHOUT_CONFIRM,
    Analysis,
    AnalysisError,
    Result,
    Settings,
    load_trace,
)
from sangerscope import acmg, exons, links, ncbi
from sangerscope.export import COLUMNS, alignment_blocks, to_delimited, to_html_report, to_json, to_pdf_report
from sangerscope.pairing import pair_files
from sangerscope.reference import Reference, ReferenceError
from sangerscope import refs
from sangerscope.refs import default_reference_dir, display_name, list_bundled, load_bundled, search
from sangerscope.symbols import GAP
from sangerscope.trace import TRACE_WIDTH, Trace
from sangerscope.variants import DELETION, DELINS, DUPLICATION, INSERTION, Indel

# Conventional electropherogram colours; the plot keeps a light surface in both themes so G (dark) stays visible.
BASE_COLOURS = {"A": "#1a8f3c", "C": "#1f5fd0", "G": "#222222", "T": "#d22b2b"}
OTHER_COLOUR = "#b0178f"
SURFACE = "#ffffff"
INK = "#333333"
GRID = "#ececec"

ASSETS = Path(__file__).resolve().parent / "assets"
ICON_PATH = ASSETS / "icon.png"

st.set_page_config(
    page_title="SangerScope",
    page_icon=str(ICON_PATH) if ICON_PATH.is_file() else None,
    layout="wide",
    initial_sidebar_state="collapsed",
    menu_items={
        "Get help": "https://github.com/alrafaykhan/SangerScope#readme",
        "Report a bug": "mailto:alrafaykhan@gmail.com?subject=SangerScope%20bug%20report",
        "About": "SangerScope: Sanger sequencing analysis. Bug reports and suggestions: alrafaykhan@gmail.com",
    },
)


# ----------------------------------------------------------------------------- data helpers


@st.cache_data(show_spinner=False)
def bundled_names(directory: str) -> list[str]:
    return list_bundled(directory)


@st.cache_data(show_spinner=False, max_entries=200)
def bundled_search(directory: str, query: str) -> list[str]:
    return search(bundled_names(directory), query)


@st.cache_data(show_spinner=False, max_entries=20)
def bundled_reference(directory: str, name: str) -> Reference:
    return load_bundled(directory, name)


@st.cache_data(show_spinner=False, ttl=6 * 3600)
def latest_release() -> str:
    """Version of the newest published release, or "" when it cannot be checked."""
    import json
    import os
    import urllib.request

    if os.environ.get("SANGERSCOPE_NO_UPDATE_CHECK"):
        return ""
    try:
        request = urllib.request.Request(
            "https://api.github.com/repos/alrafaykhan/SangerScope/releases/latest", headers={"User-Agent": "sangerscope"}
        )
        with urllib.request.urlopen(request, timeout=3) as response:
            return str(json.load(response).get("tag_name", "")).lstrip("v")
    except Exception:
        return ""


def _version_tuple(text: str) -> tuple:
    return tuple(int(x) for x in text.split(".") if x.isdigit())


@st.cache_data(show_spinner=False)
def raw_trace(data: bytes) -> Trace:
    return Trace.from_bytes(data)


def digest(data: bytes) -> str:
    return hashlib.sha1(data).hexdigest()[:12]


# ----------------------------------------------------------------------------- plots


def trace_figure(
    trace: Trace,
    x_range: tuple[float, float] | None = None,
    shade: list[tuple[float, float, str]] | None = None,
    hover: list[str] | None = None,
    extra_rows: list[tuple[str, list[str]]] | None = None,
    height: int = 260,
    y_zoom: float = 1.0,
    around_base: int | None = None,
    span: int = 90,
    overview: bool = False,
) -> go.Figure:
    """Electropherogram with the called bases under the signal.

    `shade` is a list of (x0, x1, colour) bands; `extra_rows` adds labelled rows of letters
    (one letter per called base) below the base calls.
    """
    fig = go.Figure()
    n = trace.trace_length
    # Only the part of the trace around `around_base` (1-based) is drawn: sending the whole
    # trace to the browser for every figure makes the page slow.
    first_base, last_base = 0, trace.sequence_length - 1
    lo, hi = 0, n
    if trace.sequence_length:
        # many files keep recording long after the last base: leave that empty signal out
        lo = max(0, trace.base_calls[0] - 40)
        hi = min(n, trace.base_calls[-1] + 41)
    if around_base is not None and trace.sequence_length:
        first_base = max(0, around_base - 1 - span)
        last_base = min(trace.sequence_length - 1, around_base - 1 + span)
        lo = max(0, trace.base_calls[first_base] - 8)
        hi = min(n, trace.base_calls[last_base] + 9)
    xs = list(range(lo, hi))
    top = max(1, trace.max_height) / max(0.1, y_zoom)
    for base in "ACGT":
        fig.add_trace(
            go.Scatter(
                x=xs, y=trace.channel(base)[lo:hi], mode="lines", name=base,
                line=dict(color=BASE_COLOURS[base], width=1.5), hoverinfo="skip",
            )
        )
    rows = [("Base call", list(trace.sequence))] + (extra_rows or [])
    row_gap = 0.11 * top
    for r, (label, letters) in enumerate(rows):
        y = -(r + 0.6) * row_gap
        for base in list("ACGT") + ["other"]:
            idx = [
                i for i in range(first_base, min(last_base + 1, len(letters)))
                if (letters[i] == base if base != "other" else letters[i] not in "ACGT")
            ]
            if not idx:
                continue
            fig.add_trace(
                go.Scatter(
                    x=[trace.base_calls[i] for i in idx], y=[y] * len(idx), mode="text",
                    text=[letters[i] for i in idx],
                    textfont=dict(color=BASE_COLOURS.get(base, OTHER_COLOUR), size=13, family="monospace"),
                    hovertext=[hover[i] for i in idx] if (hover and r == 0) else None,
                    hoverinfo="text" if (hover and r == 0) else "skip",
                    showlegend=False,
                )
            )
        if len(rows) > 1:
            fig.add_annotation(
                x=0, xref="paper", y=y, text=label, showarrow=False, xanchor="right", xshift=-6,
                font=dict(size=10, color="#666666"),
            )
    for x0, x1, colour in shade or []:
        fig.add_vrect(x0=x0, x1=x1, fillcolor=colour, opacity=0.28, line_width=0, layer="below")
    fig.update_layout(
        height=height + 22 * (len(rows) - 1), margin=dict(l=110 if len(rows) > 1 else 10, r=10, t=10, b=10),
        paper_bgcolor=SURFACE, plot_bgcolor=SURFACE, font=dict(color=INK),
        legend=dict(orientation="h", yanchor="bottom", y=1.0, xanchor="right", x=1, font=dict(color=INK)),
        xaxis=dict(
            range=list(x_range) if x_range else [lo, hi - 1], showgrid=False, zeroline=False, showticklabels=False,
            # a small picture of the whole trace under the plot; drag its window to move along the trace
            rangeslider=dict(visible=True, thickness=0.12, bgcolor="#f3f5f5", range=[lo, hi - 1]) if overview else None,
        ),
        yaxis=dict(range=[-(len(rows) + 0.3) * row_gap, top * 1.05], gridcolor=GRID, zeroline=False,
                   tickfont=dict(color="#777777", size=10), fixedrange=True),
        dragmode="pan", hovermode="closest",
    )
    return fig


def window(trace: Trace, base_number: int, flank: int = 14) -> tuple[float, float]:
    n = trace.sequence_length
    first = max(1, base_number - flank)
    last = min(n, base_number + flank)
    return trace.base_calls[first - 1] - 6, trace.base_calls[last - 1] + 6


def base_hover(result: Result, direction: int) -> list[str]:
    trace = result.fwd_trace if direction == 1 else result.rev_trace
    cmap = result.formatter.fwd_coordinate_map if direction == 1 else result.formatter.rev_coordinate_map
    out = []
    for i in range(trace.sequence_length):
        column = cmap.get(i + 1)
        text = f"base {i + 1}: {trace.sequence[i]} (Q{trace.q_calls[i]})"
        if column:
            ap = result.aligned_points[column - 1]
            text += f"<br>{ap.c_index}, reference {ap.ref_char}"
        out.append(text)
    return out


def alignment_html(result: Result, highlight: int | None, width: int = 80) -> str:
    aps = result.aligned_points
    css = (
        "<style>.aln{font-family:monospace;font-size:13px;line-height:1.45;white-space:pre;overflow-x:auto}"
        ".aln .h{color:#777} .aln .d{background:#ffd9d9;color:#000} .aln .q{background:#fff0bf;color:#000}"
        ".aln .s{outline:2px solid #1f5fd0;background:#dbe7ff;color:#000}</style>"
    )
    parts = [css, "<div class='aln'>"]
    for block in alignment_blocks(result, width):
        start = block["column"]
        parts.append(f"<span class='h'>{block['c_start']} … {block['c_end']}</span>\n")
        for label, row in (("Ref", block["ref"]), ("Fwd", block["fwd"]), ("Rev", block["rev"])):
            if row is None:
                continue
            cells = []
            for k, ch in enumerate(row):
                column = start + k
                mark = aps[column - 1].discrepancy
                cls = "s" if column == highlight else ("d" if mark == "*" else ("q" if mark == "+" else ""))
                cells.append(f"<span class='{cls}'>{ch}</span>" if cls else ch)
            parts.append(f"<span class='h'>{label}  </span>{''.join(cells)}\n")
        parts.append("\n")
    parts.append("</div>")
    return "".join(parts)


# ----------------------------------------------------------------------------- look


CSS = """
<style>
[data-testid="stSidebar"], [data-testid="stSidebarCollapsedControl"], [data-testid="collapsedControl"] {display: none;}
.block-container {padding-top: 1.6rem; max-width: 1280px;}
.ss-hero {display: flex; align-items: center; gap: 18px; padding: 20px 26px; border-radius: 18px;
  background: linear-gradient(120deg, #0f766e 0%, #155e75 55%, #1e3a8a 100%); color: #ffffff; margin-bottom: 14px;}
.ss-hero img {width: 62px; height: 62px; border-radius: 14px; box-shadow: 0 2px 10px rgba(0,0,0,.25);}
.ss-hero h1 {font-size: 30px; line-height: 1.1; margin: 0; padding: 0; color: #ffffff; letter-spacing: .2px;}
.ss-hero .ss-by {font-size: 13px; font-weight: 400; color: #d7f3ef; letter-spacing: 0; margin-left: 6px;}
.ss-hero p {margin: 4px 0 0; font-size: 15px; color: #d7f3ef;}
.ss-steps {display: flex; gap: 10px; margin: 0 0 14px; flex-wrap: wrap;}
.ss-step {flex: 1 1 200px; display: flex; align-items: center; gap: 10px; padding: 10px 14px; border-radius: 12px;
  background: #ffffff; border: 1px solid #dbe5e3; color: #51615e; font-size: 14px;}
.ss-step b {display: inline-flex; align-items: center; justify-content: center; width: 26px; height: 26px;
  border-radius: 50%; background: #e3ecea; color: #51615e; font-size: 13px; flex: none;}
.ss-step.done {border-color: #99d8cf; color: #0f3d38;}
.ss-step.done b {background: #0f766e; color: #ffffff;}
.ss-step.now {border-color: #0f766e; box-shadow: 0 0 0 2px rgba(15,118,110,.15); color: #0f3d38; font-weight: 600;}
.ss-step.now b {background: #ffffff; color: #0f766e; border: 2px solid #0f766e;}
.ss-card-title {display: flex; align-items: center; gap: 10px; font-size: 18px; font-weight: 650; color: #10302c; margin: 0 0 2px;}
.ss-card-title b {display: inline-flex; align-items: center; justify-content: center; width: 28px; height: 28px;
  border-radius: 50%; background: #0f766e; color: #ffffff; font-size: 14px;}
.ss-hint {color: #5b6b68; font-size: 14px; margin: 0 0 8px;}
.ss-tiles {display: flex; gap: 12px; flex-wrap: wrap; margin: 4px 0 14px;}
.ss-tile {flex: 1 1 150px; background: #ffffff; border: 1px solid #dbe5e3; border-radius: 14px; padding: 12px 16px;}
.ss-tile .n {font-size: 28px; font-weight: 700; color: #0f3d38; line-height: 1.1;}
.ss-tile .l {font-size: 13px; color: #5b6b68;}
.ss-variant {background: #ffffff; border: 1px solid #dbe5e3; border-left: 6px solid #0f766e; border-radius: 12px;
  padding: 12px 16px; margin: 6px 0 8px;}
.ss-variant .name {font-size: 20px; font-weight: 700; color: #10302c; font-family: ui-monospace, Menlo, Consolas, monospace;}
.ss-variant .sub {color: #42524f; font-size: 14px; margin-top: 2px;}
.ss-chip {display: inline-block; padding: 2px 10px; border-radius: 999px; font-size: 12px; font-weight: 600;
  background: #e6f4f1; color: #0f5c55; margin-right: 6px;}
.ss-chip.het {background: #fdf0d5; color: #7a4b00;}
.ss-chip.one {background: #eceff3; color: #3d4a5c;}
.ss-foot {color: #6b7a77; font-size: 12px; margin-top: 26px; text-align: center;}
div[data-testid="stFileUploader"] section {border-radius: 12px;}
</style>
"""


def icon_data_uri() -> str:
    import base64

    if not ICON_PATH.is_file():
        return ""
    return "data:image/png;base64," + base64.b64encode(ICON_PATH.read_bytes()).decode()


def hero() -> None:
    st.markdown(CSS, unsafe_allow_html=True)
    uri = icon_data_uri()
    image = f'<img src="{uri}" alt="">' if uri else ""
    st.markdown(
        f'<div class="ss-hero">{image}<div><h1>SangerScope <span class="ss-by">by Rafay Khan</span></h1>'
        f"<p>Analyse Sanger sequencing traces: variants, organism identification and CRISPR editing</p></div></div>",
        unsafe_allow_html=True,
    )


def stepper(current: int, labels: list[str] | None = None) -> None:
    """Progress strip; `current` is the step the user is on (1-4)."""
    labels = labels or ["Choose the reference", "Add trace files", "Check trimming and run", "Review the variants"]
    parts = []
    for i, label in enumerate(labels, 1):
        cls = "done" if i < current else ("now" if i == current else "")
        mark = "✓" if i < current else str(i)
        parts.append(f'<div class="ss-step {cls}"><b>{mark}</b>{label}</div>')
    st.markdown('<div class="ss-steps">' + "".join(parts) + "</div>", unsafe_allow_html=True)


def card_title(number: int, title: str, hint: str = "") -> None:
    st.markdown(f'<div class="ss-card-title"><b>{number}</b>{title}</div>', unsafe_allow_html=True)
    if hint:
        st.markdown(f'<p class="ss-hint">{hint}</p>', unsafe_allow_html=True)


# ----------------------------------------------------------------------------- inputs


SOURCES = ["Human genes", "Any organism (NCBI)", "My saved references", "My own file"]


@st.cache_data(show_spinner=False, ttl=3600)
def ncbi_search_genes(organism: str, gene: str):
    return ncbi.search_genes(organism, gene)


@st.cache_data(show_spinner=False, ttl=3600)
def ncbi_search_records(organism: str, gene: str):
    return ncbi.search_records(organism, gene)


@st.cache_data(show_spinner=False, ttl=3600)
def ncbi_record_info(accession: str):
    return ncbi.record_info(accession)


def _use_downloaded(reference: Reference) -> None:
    """Save a downloaded reference and make it the selected one."""
    path = ncbi.save_reference(reference)
    st.session_state["ncbi_reference_path"] = str(path)


def _gene_picker(info, preselect: str = "") -> None:
    """List the coding sequences of a record and download the chosen one."""
    st.caption(f"{info.accession} · {info.title} · {info.length:,} bases · {len(info.genes):,} coding sequences")
    options = info.genes
    index = 0
    if preselect:
        matches = ncbi.find_gene(info, preselect)
        if matches:
            index = options.index(matches[0])
    choice = st.selectbox(
        "Gene", range(len(options)), index=index, format_func=lambda i: options[i].label,
        help="Type in the box to search the list by gene name or product.", key=f"gene_{info.accession}",
    )
    if st.button("Use this gene", key=f"use_{info.accession}", type="primary"):
        with st.spinner("Downloading the gene from NCBI…"):
            _use_downloaded(ncbi.reference_for_cds(info.accession, options[choice]))


def ncbi_panel() -> Reference | None:
    st.caption("Looks the gene up at NCBI. Only the words you type here are sent; your trace files are not.")
    by_name, by_accession = st.tabs(["By organism and gene", "By accession"])
    try:
        with by_name:
            with st.form("ncbi_name"):
                c1, c2 = st.columns([3, 2])
                organism = c1.text_input("Organism", placeholder="for example Mycobacterium tuberculosis")
                gene = c2.text_input("Gene", placeholder="for example rpoB")
                if st.form_submit_button("Search NCBI"):
                    st.session_state["ncbi_query"] = (organism.strip(), gene.strip())
            query = st.session_state.get("ncbi_query")
            if query and all(query):
                with st.spinner("Searching NCBI…"):
                    hits = ncbi_search_genes(*query)
                if hits:
                    choice = st.selectbox(
                        f"Found {len(hits)} gene{'s' if len(hits) != 1 else ''}", range(len(hits)),
                        format_func=lambda i: hits[i].label,
                    )
                    if st.button("Use this gene", key="use_hit", type="primary"):
                        with st.spinner("Downloading the gene from NCBI…"):
                            _use_downloaded(ncbi.reference_for_hit(hits[choice]))
                else:
                    with st.spinner("Searching NCBI sequence records…"):
                        records = ncbi_search_records(*query)
                    if not records:
                        st.warning(
                            f"NCBI has no gene “{query[1]}” for “{query[0]}”. Check the spelling, try the full "
                            "species name, or use the accession of a sequence that contains the gene."
                        )
                    else:
                        st.info(
                            "This gene is not in the organism's reference genome, but these sequence records carry it. "
                            "Choose one."
                        )
                        choice = st.selectbox("Sequence record", range(len(records)), format_func=lambda i: records[i].label)
                        with st.spinner("Reading the gene list of the record…"):
                            info = ncbi_record_info(records[choice].accession)
                        _gene_picker(info, preselect=query[1])
            elif query:
                st.warning("Type both an organism and a gene name.")
        with by_accession:
            with st.form("ncbi_accession"):
                accession = st.text_input(
                    "NCBI accession", placeholder="for example NC_045512.2",
                    help="The accession of a genome, plasmid or gene record in NCBI Nucleotide (GenBank or RefSeq).",
                )
                if st.form_submit_button("Look up"):
                    st.session_state["ncbi_accession_value"] = accession.strip()
            accession = st.session_state.get("ncbi_accession_value")
            if accession:
                with st.spinner("Reading the record from NCBI…"):
                    info = ncbi_record_info(accession)
                _gene_picker(info)
    except ncbi.NcbiError as ex:
        st.error(str(ex))

    path = st.session_state.get("ncbi_reference_path")
    if path and Path(path).is_file():
        return Reference.from_file(path)
    return None


def choose_reference() -> tuple[Reference | None, bool]:
    """Reference picker; returns the reference and whether it is a custom (uploaded) one."""
    card_title(1, "Reference", "The gene your traces are compared with.")
    source = st.radio("Reference source", SOURCES, horizontal=True, label_visibility="collapsed")
    custom = source == "My own file"
    try:
        if source == "Human genes":
            directory = default_reference_dir()
            names = bundled_names(str(directory))
            if not names:
                st.warning(f"No built-in references were found in {directory}. Use another source.")
                return None, False
            on_demand = refs.downloads_on_demand(directory)
            query = st.text_input(
                "Enter gene name or RefSeq accession (press Enter)", placeholder="Type a gene, for example BRCA2",
                help=f"{len(names):,} human RefSeq transcripts are available."
                + (" Each one is downloaded from the internet the first time you use it (a few seconds) and then "
                   f"kept on this computer, so it works offline afterwards. Kept in {refs.cache_dir()}" if on_demand else ""),
            )
            if not query:
                return None, False
            matches = bundled_search(str(directory), query)
            if not matches:
                st.warning(f"Nothing matches “{query}”. Check the spelling, or use another source.")
                return None, False
            name = st.selectbox(
                f"Transcript ({len(matches)} match{'es' if len(matches) != 1 else ''})", matches, format_func=display_name,
                help="A gene can have several transcripts. ★ marks the MANE Select transcript, the one "
                "recommended for clinical reporting. Pick the one your laboratory reports against.",
            )
            if on_demand and not refs.is_downloaded(name):
                with st.spinner(f"Downloading {name} (only the first time)…"):
                    return bundled_reference(str(directory), name), False
            return bundled_reference(str(directory), name), False
        if source == "Any organism (NCBI)":
            return ncbi_panel(), False
        if source == "My saved references":
            saved = ncbi.list_saved_references()
            if not saved:
                st.info("Nothing saved yet. Genes you download under “Any organism (NCBI)” are kept here for offline use.")
                return None, False
            name = st.selectbox("Saved reference", saved, help=f"Stored in {ncbi.user_reference_dir()}")
            return Reference.from_file(ncbi.user_reference_dir() / f"{name}.fasta"), False
        upload = st.file_uploader(
            "FASTA or GenBank file", type=["fasta", "fa", "txt", "gb", "gbk"],
            help="In a FASTA file, write coding regions in UPPER CASE and everything else in lower case.",
        )
        if upload is None:
            return None, True
        reference = Reference.from_bytes(upload.getvalue(), upload.name)
        if not reference.is_ready:
            if not reference.transcripts:
                st.error("No coding sequence (CDS) for the gene was found in the GenBank file.")
                return None, True
            labels = [f"{i + 1}: {tv.description or 'CDS'} ({tv.size} bp)" for i, tv in enumerate(reference.transcripts)]
            choice = st.selectbox("Transcript variant", labels)
            reference.select_transcript(labels.index(choice))
        return reference, True
    except (ReferenceError, OSError) as ex:
        st.error(str(ex))
        return None, custom


def advanced_settings(custom_reference: bool) -> Settings:
    with st.expander("Advanced settings (the defaults suit most samples)"):
        c1, c2, c3, c4 = st.columns(4)
        cutoff = c1.number_input(
            "Double peak cutoff", 0.05, 1.0, DEFAULT_SECOND_PEAK_CUTOFF, 0.05,
            help="How high a second peak must be, relative to the main peak, to count as heterozygous. "
            "Lower it to 0.1-0.2 to look for somatic (low-level) variants; expect more false positives.",
        )
        gop = c2.number_input(
            "Gap opening penalty", 1, 1000, DEFAULT_GAP_OPEN_PENALTY, 10,
            help="Raised automatically when a heterozygous indel is split by the alignment. Rarely needs changing.",
        )
        delins = c3.number_input(
            "Matches that end a delins", 1, 10, DEFAULT_DELINS_CUTOFF, 1,
            help="Consecutive matching bases that end a delins variant. Higher values give longer inserted "
            "sequences in poor traces.",
        )
        first_number = 1
        if custom_reference:
            first_number = c4.number_input(
                "First coding base number", 1, 1_000_000, 1, 1,
                help="Only for a custom reference that does not start at c.1.",
            )
    return Settings(float(cutoff), int(gop), int(delins), int(first_number))


def upload_key(name: str) -> str:
    """Key of a file upload box; it changes when the box is emptied with "Remove all files"."""
    return f"{name}_{st.session_state.get(name + '__version', 0)}"


def _remove_uploads(names: tuple, results: tuple) -> None:
    for name in names:
        st.session_state[name + "__version"] = st.session_state.get(name + "__version", 0) + 1
    for key in results:
        st.session_state.pop(key, None)


def remove_all_button(names: tuple, results: tuple, key: str) -> None:
    """One click empties the upload boxes and clears the results of those files, so new files can be added."""
    st.button("Remove all files", key=key, icon=":material/delete_sweep:", on_click=_remove_uploads,
              args=(names, results), help="Removes every file from the upload box(es) and clears their results, "
                                          "so that you can add other files and continue.")


def trim_panel(label: str, key: str, data: bytes) -> tuple[int, int] | None:
    """Shows the raw trace with the trimming and returns the trim positions to use (None on error)."""
    try:
        raw = raw_trace(data)
    except Exception:
        st.error(f"{label}: this file could not be read. It must be an .ab1 file on which base calling has been done.")
        return None
    if raw.sequence_length < 30:
        st.error(f"{label}: the trace is too short (fewer than 30 bases).")
        return None
    auto = raw.suggested_trim()
    first, last = raw.kept_bases(*auto)
    if first == 0:
        first, last = 1, raw.sequence_length
    needs_review = not raw.trim_is_unremarkable(auto[0], auto[1], DEFAULT_TRIM_WITHOUT_CONFIRM)
    title = f"{label}: bases {first} to {last} of {raw.sequence_length} will be used"
    with st.expander(("⚠️ " if needs_review else "✅ ") + title + (" — please check" if needs_review else ""), expanded=needs_review):
        if needs_review:
            st.warning(
                "A long stretch is cut off at one end. If this sample has a heterozygous insertion or deletion, "
                "the double peaks it causes look like poor quality and get cut off. Drag the slider to keep the "
                "double peaks, but not the noise at the very end."
            )
        chosen = st.slider("Bases to use", 1, raw.sequence_length, (first, last), key=f"trim_{key}_{digest(data)}")
        positions = auto if chosen == (first, last) else raw.positions_for_bases(*chosen)
        start_x = max(0, positions[0] // TRACE_WIDTH)
        end_x = min(raw.trace_length, positions[1] // TRACE_WIDTH)
        # the plot opens at the start of the trace; the strip below it shows the whole trace
        first_view = raw.base_calls[0] - 40, raw.base_calls[min(raw.sequence_length - 1, 89)] + 6
        fig = trace_figure(
            raw,
            x_range=first_view,
            shade=[(0, start_x, "#7f8fa6"), (end_x, raw.trace_length, "#7f8fa6")],
            hover=[f"base {i + 1}: {raw.sequence[i]} (Q{raw.q_calls[i]})" for i in range(raw.sequence_length)],
            height=260, y_zoom=peak_height_control(f"trim_{key}"), overview=True,
        )
        st.plotly_chart(fig, width="stretch", key=f"trimfig_{key}", config={"scrollZoom": True, "displaylogo": False})
        st.caption(
            "Showing the start of the trace. Grey areas are cut off. Drag the window in the strip below to move "
            "along the whole trace; scroll to zoom."
        )
    return positions


# ----------------------------------------------------------------------------- results

QUALITY = {"good": "🟢 Good", "check": "🟠 Check", "poor": "🔴 Poor"}
PEAK_SHAPE = {"typical": "🟢 typical", "check": "🟠 check", "not typical": "🔴 not typical"}


def clinical_flag(value):
    """A ClinVar or ACMG label with a coloured dot: 🔴 (likely) pathogenic, 🟠 uncertain or conflicting,
    🟢 (likely) benign. Other labels (drug response, risk factor, none) are left as they are, and a mixed
    assertion such as "Pathogenic/Uncertain" is not treated as pathogenic."""
    if not value or value == "—":
        return value
    label = str(value).lower().replace("_", " ").split(" (")[0].strip()
    terms = {part.strip() for part in label.split("/")}
    if terms <= {"pathogenic", "likely pathogenic"}:
        dot = "🔴"
    elif terms <= {"benign", "likely benign"}:
        dot = "🟢"
    elif "uncertain" in label or "conflict" in label or label == "vus":
        dot = "🟠"
    else:
        return value
    return f"{dot} {value}"
ZYGOSITY = {"hetero": "Heterozygous", "homo": "Homozygous"}
FOUND_IN = {"Fwd, Rev": "Forward and reverse", "Fwd": "Forward only", "Rev": "Reverse only"}


def variant_chips(variant) -> str:
    het = variant.zygosity == "hetero"
    both = variant.hit_count == 2
    return (
        f'<span class="ss-chip {"het" if het else ""}">{ZYGOSITY.get(variant.zygosity, variant.zygosity)}</span>'
        f'<span class="ss-chip {"" if both else "one"}">{FOUND_IN.get(variant.detected_in, variant.detected_in)}</span>'
    )




def _filter_store(store_key: str, values) -> set:
    """The values ticked in a filter. Kept apart from the checkbox widgets, whose state Streamlit
    discards when their panel is closed, so that a filter survives every page update."""
    if store_key not in st.session_state:
        st.session_state[store_key] = set(values)
    return st.session_state[store_key]


def _toggle_value(store_key: str, value: str, widget_key: str, version_key: str) -> None:
    store = st.session_state[store_key]
    (store.add if st.session_state[widget_key] else store.discard)(value)
    # new widget identities: a stale value re-sent by the browser for the old ones is ignored
    st.session_state[version_key] = st.session_state.get(version_key, 0) + 1


def _set_values(store_key: str, values: list, on: bool, version_key: str) -> None:
    store = st.session_state[store_key]
    for value in values:
        (store.add if on else store.discard)(value)
    st.session_state[version_key] = st.session_state.get(version_key, 0) + 1


def _reset_filters(entries: list) -> None:
    """entries: (store key, all values, version key, search key) per column."""
    for store_key, values, version_key, search_key in entries:
        st.session_state[store_key] = set(values)
        st.session_state[version_key] = st.session_state.get(version_key, 0) + 1
        st.session_state[search_key] = ""


def _search_matches(values, text: str) -> list:
    """Values containing the typed text, ignoring case."""
    text = text.strip().lower()
    return [v for v in values if not text or text in str(v).lower()]


FILTER_SKIP = {"Variant", "Protein effect", "Can also be written as", "ACMG points"}  # nearly unique per row: not filtered


def acmg_parts(label: str) -> tuple[str, object]:
    """("Likely pathogenic", 6) from "Likely pathogenic (6)": the class is filtered, the points are shown beside it."""
    import re

    match = re.match(r"^(.*?) \((-?\d+)\)$", label or "")
    if not match:
        return (label or "—"), ""
    return match.group(1), int(match.group(2))


def table_filters(table: pd.DataFrame, key: str) -> pd.Series:
    """Excel-style filters above a table: one button per column with a search box, a checkbox per value
    and its count, n (%). Returns a boolean mask of the rows that pass every filter."""
    import hashlib

    columns = [c for c in table.columns if c not in FILTER_SKIP]
    mask = pd.Series(True, index=table.index)
    if not columns or table.empty:
        return mask
    total = len(table)
    buttons = st.columns(min(len(columns), 5))
    reset_entries = []
    for n, column in enumerate(columns):
        values = table[column].astype(str)
        counts = values.value_counts()
        base = f"filter_{key}_{column}"
        store_key = f"{base}__kept"
        kept_set = _filter_store(store_key, counts.index)
        kept = [v for v in counts.index if v in kept_set]
        search_key = f"{base}__search"
        visible = _search_matches(list(counts.index), st.session_state.get(search_key, ""))
        version_key = f"{base}__version"
        version = st.session_state.get(version_key, 0)
        reset_entries.append((store_key, list(counts.index), version_key, search_key))
        widget_keys = {v: f"{base}_{hashlib.md5(v.encode()).hexdigest()[:10]}_{version}" for v in counts.index}
        label = column if len(kept) == len(counts) else f"{column} ({len(kept)} of {len(counts)})"
        with buttons[n % len(buttons)].popover(label, icon=":material/filter_list:", use_container_width=True):
            st.caption(f"{column} · {total} variants")
            typed = st.text_input("Search", key=search_key, placeholder="Search", label_visibility="collapsed")
            left, right = st.columns(2)
            left.button("Select all results" if typed.strip() else "Select all", key=f"{base}__all_{version}",
                        on_click=_set_values, args=(store_key, visible, True, version_key), use_container_width=True)
            right.button("Clear results" if typed.strip() else "Clear", key=f"{base}__none_{version}",
                         on_click=_set_values, args=(store_key, visible, False, version_key), use_container_width=True)
            if not visible:
                st.caption("No value matches.")
            for value in visible:
                count = int(counts[value])
                st.checkbox(f"{value} — {count} ({count / total:.0%})", value=value in kept_set,
                            key=widget_keys[value], on_change=_toggle_value,
                            args=(store_key, value, widget_keys[value], version_key))
        mask &= values.isin(kept)
    shown = int(mask.sum())
    if shown < total:
        left, right = st.columns([4, 1])
        left.caption(f"Showing {shown} of {total} variants ({shown / total:.0%}) after filtering.")
        right.button("Reset filters", icon=":material/filter_list_off:", key=f"filter_{key}__reset",
                     on_click=_reset_filters, args=(reset_entries,), use_container_width=True)
    return mask


@st.cache_data(show_spinner=False, max_entries=200)
def acmg_data(transcript: str, specs: tuple, _reference) -> dict:
    return acmg.gather(_reference, transcript, dict(specs))


def score_acmg(result: Result) -> str:
    """Attach automated ACMG evidence to the variants of a human result; returns a message or ""."""
    transcript = acmg.human_transcript(result.reference)
    for v in result.variants:
        v.acmg = None
    if not transcript or not result.variants:
        return ""
    specs = tuple(sorted((i, acmg.variant_spec(v)) for i, v in enumerate(result.variants)))
    try:
        data = acmg_data(transcript, specs, result.reference)
        acmg.apply(result.variants, result.reference, data)
    except acmg.AcmgError as ex:
        return f"ACMG evidence could not be scored: {ex}. Check the internet connection."
    except Exception as ex:  # an unexpected answer of an online service must not stop the analysis
        for v in result.variants:
            v.acmg = None
        return f"ACMG evidence could not be scored ({type(ex).__name__}: {ex}). The variants are shown without it."
    missing = sum(1 for v in result.variants if v.acmg is None)
    return f"{missing} variant(s) could not be placed on the genome, so they have no ACMG evidence." if missing else ""


ACMG_COLOUR = {"Pathogenic": "#8a1c1c", "Likely pathogenic": "#b45309", "Uncertain significance": "#475569",
               "Likely benign": "#1d4ed8", "Benign": "#14532d"}


def acmg_box(variant) -> None:
    result = variant.acmg
    if result is None:
        return
    colour = ACMG_COLOUR.get(result.classification, "#475569")
    if result.source == "GeneBe":
        rows = ("<li>" + ", ".join(f"<b>{c.code}</b>" for c in result.criteria) + "</li>") if result.criteria \
            else "<li>no criterion was met</li>"
    else:
        rows = "".join(
            f"<li><b>{c.code}</b> ({c.points:+d}): {c.reason}</li>" for c in result.criteria
        ) or "<li>no automatically assessable criterion was met</li>"
    extra = []
    if result.clinvar:
        extra.append(f"ClinVar: <b>{result.clinvar}</b>")
    if result.gnomad_af is not None:
        extra.append("gnomAD v4: " + ("absent" if result.gnomad_af == 0 else f"allele frequency {result.gnomad_af:.4%}"))
    if result.revel is not None:
        extra.append(f"REVEL {result.revel:.3f}")
    st.markdown(
        f'<div class="ss-variant" style="border-left-color:{colour}">'
        f'<div class="sub">ACMG classification (automated, {result.source})'
        + (f' &nbsp;·&nbsp; <a href="{result.url}" target="_blank">Open in GeneBe ↗</a>' if result.url else "")
        + "</div>"
        f'<div class="name" style="color:{colour}">{result.label}</div>'
        f'<ul style="margin:6px 0 4px 18px;padding:0;font-size:14px">{rows}</ul>'
        + (f'<div class="sub">{" · ".join(extra)}</div>' if extra else "")
        + "</div>",
        unsafe_allow_html=True,
    )
    with st.expander("About this automated classification"):
        st.markdown("  \n".join("• " + n for n in result.notes))
        st.caption(
            "Points follow Tavtigian et al. 2020 (≥10 pathogenic, 6–9 likely pathogenic, 0–5 uncertain, −1 to −6 "
            "likely benign, ≤−7 benign). An automated classification is a starting point for a qualified reviewer, "
            "not a final classification; evidence such as segregation, de novo status and phenotype must be added."
        )


KNOWN_ICON = {"heterozygous": "🧬 Heterozygous", "homozygous": "🧬 Homozygous", "absent": "✅ Not present",
              "other": "⚠️ A different change", "not covered": "⬜ Not covered", "check": "⚠️ Check the traces",
              "invalid": "❓ Not understood"}


def known_variants_input(key: str) -> list[str]:
    """Text box for the variants to check; the list is kept while the user moves between samples."""
    from sangerscope.coverage import parse_list

    text = st.text_area(
        "Known variants to check (optional)", key=key, height=90,
        placeholder="One per line in c. notation, for example\nc.743G>A\nc.357_368del",
        help="For each variant, SangerScope reads the genotype at exactly that position and reports it as "
             "heterozygous, homozygous, not present or not covered — for example for familial variants or to "
             "confirm a result from NGS.",
    )
    return parse_list(text)


def known_table(calls) -> pd.DataFrame:
    return pd.DataFrame([{"Variant": c.variant, "Result": KNOWN_ICON.get(c.status, c.label), "Details": c.detail}
                         for c in calls])


def coverage_panel(result: Result) -> None:
    from sangerscope.coverage import coverage

    cov = coverage(result)
    st.markdown(f"**{cov.statement}**")
    if cov.segments:
        two = result.fwd_trace is not None and result.rev_trace is not None
        st.dataframe(pd.DataFrame([
            {"Coding part": seg.label, "From": seg.first, "To": seg.last, "Coding bases": seg.total,
             "Analysed": f"{seg.analysed} ({100 * seg.analysed / seg.total:.0f}%)"}
            | ({"On both strands": f"{seg.both} ({100 * seg.both / seg.total:.0f}%)"} if two else {})
            for seg in cov.segments
        ]), width="stretch", hide_index=True)
    if cov.ranges:
        st.caption("A position counts as analysed when at least one trace has a base there with quality Q20 or higher. "
                   "Parts of coding exons that are not analysed need another read or primer pair (see the primer "
                   "design under the reference).")


def resistance_hits(result: Result) -> list:
    from sangerscope import resistance

    try:
        return resistance.annotate(result)
    except Exception:
        return []


def resistance_banner(result: Result, hits: list) -> None:
    from sangerscope import resistance

    note = resistance.catalogue_note(result.reference)
    for h in hits:
        st.error(f"**{h.variant} {h.protein} — {h.drug}: {h.level}.** {h.note} *Source: {h.source}.*",
                 icon=":material/medication:")
    if note:
        st.caption(("No known resistance mutation found. " if not hits else "") + note)


def save_history(kind: str, samples: list, reference: str, summary: str, files: dict, analyst: str = "") -> None:
    """Called when a report is downloaded: keeps the exact file in the history (if switched on)."""
    from sangerscope import history

    try:
        history.add(kind, samples, reference, summary, files, analyst)
    except OSError:
        pass


def primer_panel(reference: Reference) -> None:
    """Primer design for an exon or any c. range of the chosen reference."""
    from sangerscope import primers

    exon_targets = primers.targets(reference)
    if not exon_targets:
        st.caption("Primer design needs a reference with marked coding regions.")
        return
    choice = st.selectbox("Target", [t[0] for t in exon_targets] + ["Custom range…"], key="primer_target")
    if choice == "Custom range…":
        c1, c2 = st.columns(2)
        first_c = c1.text_input("From (c. position)", "c.1", key="primer_from")
        last_c = c2.text_input("To (c. position)", "c.100", key="primer_to")
        lookup = {primers.c_notation(reference, g): g for g in range(1, len(reference.sequence) + 1)}
        first, last = lookup.get(first_c.strip()), lookup.get(last_c.strip())
        label = f"{first_c.strip()} to {last_c.strip()}"
    else:
        _, first, last = next(t for t in exon_targets if t[0] == choice)
        label = choice.split(" (")[0]
    margin = st.slider("Distance of the primers from the target (bases)", 30, 120, primers.MARGIN, 5, key="primer_margin",
                       help="The first 30–50 bases of a Sanger read are unreadable; keep the target further away.")
    if st.button("Design primers", key="primer_go", icon=":material/biotech:"):
        if first is None or last is None:
            st.error("Write the positions as in the variant names, for example c.376-20 or c.672+15.")
            return
        try:
            with st.spinner("Designing primers (Primer3)…"):
                st.session_state["primer_result"] = (reference.name, primers.design(reference, first, last, label, margin))
        except primers.PrimerError as ex:
            st.error(str(ex))
            st.session_state.pop("primer_result", None)
    stored = st.session_state.get("primer_result")
    if stored and stored[0] == reference.name:
        for pairs in stored[1]:
            st.markdown(f"**{pairs[0].target}** — covers {pairs[0].covers}")
            st.dataframe(pd.DataFrame([{
                "Pair": k, "Forward primer (5'→3')": p.left, "Reverse primer (5'→3')": p.right,
                "Tm (°C)": f"{p.left_tm} / {p.right_tm}", "GC %": f"{p.left_gc:.0f} / {p.right_gc:.0f}",
                "Product (bp)": p.product, "Forward at": p.left_c, "Reverse at": p.right_c,
            } for k, p in enumerate(pairs, 1)]), width="stretch", hide_index=True)
        st.download_button("Download the primers (TSV)", primers.to_tsv(stored[1]), "primers.tsv",
                           "text/tab-separated-values", key="primer_dl")
        st.caption("Primer3 with Tm 57–63 °C, 18–26 bases, GC 30–70%. Common SNPs in the primer sites are not checked: "
                   "check the primers (for example with SNPCheck or UCSC In-Silico PCR) before ordering.")


def show_results(result: Result, fwd_name: str, rev_name: str) -> None:
    variants = result.variants
    for message in result.messages:
        st.info(message.replace("\n", "  \n"))
    if st.session_state.get("acmg_message"):
        st.warning(st.session_state["acmg_message"])
    for q in result.trace_quality:
        if q.level == "poor":
            st.error(
                f"**{q.label}: poor sequence quality** ({'; '.join(q.notes)}). Variants from this trace may be "
                "artefacts. Repeat the sequencing, or rely only on variants confirmed in a good trace."
            )
        elif q.level == "check":
            st.warning(f"**{q.label}: reduced sequence quality** ({'; '.join(q.notes)}). Check each variant in the trace.")

    two_traces = result.fwd_trace is not None and result.rev_trace is not None
    hetero = sum(1 for v in variants if v.zygosity == "hetero")
    both = sum(1 for v in variants if v.hit_count == 2)
    tiles = [
        (len(variants), "variant" + ("" if len(variants) == 1 else "s") + " found"),
        (hetero, "heterozygous"),
        (len(variants) - hetero, "homozygous"),
    ]
    if two_traces:
        tiles.append((both, "seen in both traces"))
    doubtful = sum(1 for v in variants if v.quality != "good")
    tiles.append((doubtful, "to check (signal quality)"))
    st.markdown(
        '<div class="ss-tiles">' + "".join(f'<div class="ss-tile"><div class="n">{n}</div><div class="l">{l}</div></div>' for n, l in tiles) + "</div>",
        unsafe_allow_html=True,
    )

    has_hetero_view = result.fwd_hetero is not None or result.rev_hetero is not None
    names = ["Variants", "Known variants", "Coverage", "Alignment"] + (["Heterozygous indel"] if has_hetero_view else []) + ["Download"]
    tabs = dict(zip(names, st.tabs(names)))

    selected = None
    poor = [v for v in variants if v.quality == "poor"]
    shown = variants
    hits = resistance_hits(result)
    resistant = {h.variant: h for h in hits}
    with tabs["Known variants"]:
        from sangerscope.coverage import check_known

        wanted = known_variants_input("known_variants")
        known = check_known(result, wanted) if wanted else []
        st.session_state["known_calls"] = known
        if known:
            st.dataframe(known_table(known), width="stretch", hide_index=True)
            st.caption("The results are printed in the PDF report. Heterozygous: both the reference and the variant base "
                       "are seen; not present: only the reference base, read with good quality.")
    with tabs["Coverage"]:
        coverage_panel(result)
    with tabs["Variants"]:
        resistance_banner(result, hits)
        if not variants:
            st.success("No variant was found: the traces match the reference over the region they cover.")
        else:
            if poor:
                show_poor = st.toggle(
                    f"Show the {len(poor)} variant{'s' if len(poor) != 1 else ''} with poor signal quality",
                    value=True, key="show_poor",
                    help="Calls from noisy stretches are usually artefacts. Switch this off to hide them.",
                )
                if not show_poor:
                    shown = [v for v in variants if v.quality != "poor"]
        st.session_state["shown_variants"] = shown
        if variants and not shown:
            st.warning("Every variant found has poor signal quality, and those are switched off.")
        elif shown:
            variants = shown
            table = pd.DataFrame(
                [
                    {
                        **({"Exon/intron": v.exon_intron or "—"} if any(x.exon_intron for x in variants) else {}),
                        "Variant": v.hgvs,
                        "Protein effect": v.protein,
                        "Effect type": v.consequence,
                        "Zygosity": ZYGOSITY.get(v.zygosity, v.zygosity),
                        "Signal quality": QUALITY[v.quality],
                        "Peak shape": PEAK_SHAPE.get(v.peak_shape, ""),
                        **({"ACMG (automated)": clinical_flag(v.acmg.classification) if v.acmg else "—",
                            "ACMG points": v.acmg.points if v.acmg else "",
                            "ClinVar": clinical_flag((v.acmg.clinvar if v.acmg else "") or "—")}
                           if any(x.acmg for x in variants) else {}),
                        "Found in": FOUND_IN.get(v.detected_in, v.detected_in),
                        **({"Resistance": f"{resistant[v.hgvs].drug}" if v.hgvs in resistant else "—"} if resistant else {}),
                        "Can also be written as": v.to_dict()["equivalent_expressions"],
                    }
                    for v in variants
                ]
            )
            st.caption(
                "Click a row to look at that variant in the traces. Signal quality: 🟢 clean signal · "
                "🟠 look at the trace before reporting · 🔴 do not report without repeating or confirming. "
                "ACMG and ClinVar: 🔴 pathogenic or likely pathogenic · 🟠 uncertain significance or conflicting · "
                "🟢 benign or likely benign. "
                "Peak shape (heterozygous SNVs): whether the double peak looks like a real heterozygote — two "
                "co-centred peaks of normal shape, above the background, not colour bleed-through. "
                "ACMG (automated): classification by GeneBe (research use only), or SangerScope's partial scoring "
                "when GeneBe has no answer; not a final classification."
            )
            mask = table_filters(table, f"single_{abs(hash(str(st.session_state.get('signature')))) % 10**8}")
            table = table[mask].reset_index(drop=True)
            variants = [v for v, keep in zip(variants, mask) if keep]
            if not variants:
                st.info("No variant passes the filters. Tick more values above the table.")
            else:
                event = st.dataframe(
                    table, width="stretch", hide_index=True, on_select="rerun", selection_mode="single-row",
                    key=f"variant_table_{abs(hash(tuple(id(v) for v in variants))) % 10**8}",
                )
                rows = event.selection.rows if event and event.selection else []
                selected = variants[rows[0]] if rows and rows[0] < len(variants) else variants[0]
                show_variant(result, selected)

    with tabs["Alignment"]:
        st.caption(
            "Red: differs from the reference. Yellow: matches, but the base quality is low. "
            "Blue outline: the variant selected in the Variants tab."
        )
        st.markdown(alignment_html(result, selected.alignment_index if selected else None), unsafe_allow_html=True)

    if has_hetero_view:
        with tabs["Heterozygous indel"]:
            st.caption(
                "After a heterozygous insertion or deletion the two copies of the gene are out of step, so every "
                "position shows two peaks. Below, the two copies are separated again."
            )
            hetero_zoom = peak_height_control("hetero")
            for label, hetero_trace, trace in (
                ("Forward trace", result.fwd_hetero, result.fwd_trace), ("Reverse trace", result.rev_hetero, result.rev_trace)
            ):
                if hetero_trace is None:
                    continue
                n = trace.sequence_length
                start = hetero_trace.double_peak_start_index
                sub, sub2 = list(hetero_trace.subtracted_seq), list(hetero_trace.subtracted_seq2)
                other = (sub2 + sub) if hetero_trace.direction == 1 else (sub + sub2)
                other = (other + [" "] * n)[:n]
                kind = "insertion" if hetero_trace.ins_or_del == 1 else "deletion"
                st.markdown(
                    f"**{label}** · double peaks start at base {start} · the copies are shifted by "
                    f"{hetero_trace.indel_size} base{'s' if hetero_trace.indel_size != 1 else ''} ({kind})"
                )
                fig = trace_figure(
                    trace, x_range=window(trace, start, 22),
                    shade=[(trace.base_calls[start - 1] - 5, trace.base_calls[start - 1] + 5, "#f5c542")],
                    extra_rows=[("Reference copy", list(hetero_trace.ref_seq)), ("Other copy", other)],
                    hover=base_hover(result, hetero_trace.direction),
                    y_zoom=hetero_zoom, around_base=start, span=140,
                )
                st.plotly_chart(fig, width="stretch", key=f"hetfig_{label}", config={"scrollZoom": True, "displaylogo": False})

    with tabs["Download"]:
        stem = Path(fwd_name or rev_name or "sangerscope").stem
        c1, c2 = st.columns(2)
        sample = c1.text_input("Sample ID (printed on the report)", key="sample_id")
        analyst = c2.text_input("Analyst (printed on the report)", key="analyst")
        listed = st.session_state.get("shown_variants", result.variants)
        if len(listed) != len(result.variants):
            st.caption(
                f"The report lists the {len(listed)} variant(s) shown in the Variants tab and mentions that "
                f"{len(result.variants) - len(listed)} with poor signal quality were left out. The table and data files contain all of them."
            )
        c1, c2, c3 = st.columns(3)
        with c1:
            st.markdown("**Report**  \nA page to print or file, with the variants, trace pictures and the alignment.")
            known_calls = st.session_state.get("known_calls") or []
            report = to_pdf_report(result, fwd_name, rev_name, sample, analyst, listed, known_calls, hits)
            summary = (f"{len(result.variants)} variant(s)" + (": " + ", ".join(v.hgvs for v in result.variants[:6])
                                                               if result.variants else "")
                       + (f"; known variants: " + ", ".join(f"{c.variant} {c.label.lower()}" for c in known_calls)
                          if known_calls else ""))
            st.download_button(
                "Download report (PDF)", report, f"{sample or stem}_report.pdf", "application/pdf", type="primary",
                on_click=save_history,
                args=("variants", [sample or stem], result.reference.name, summary,
                      {f"{sample or stem}_report.pdf": report, f"{sample or stem}_variants.tsv":
                       to_delimited(result, extra={"sample": sample} if sample else None)}, analyst),
            )
        with c2:
            st.markdown("**Table**  \nThe variant list for Excel or a laboratory information system.")
            st.download_button(
                "Download table (TSV)", to_delimited(result, extra={"sample": sample} if sample else None),
                f"{sample or stem}_variants.tsv", "text/tab-separated-values",
            )
        with c3:
            st.markdown("**Data**  \nThe variants and the run settings, for other software.")
            st.download_button("Download data (JSON)", to_json(result, fwd_name, rev_name), f"{sample or stem}_variants.json", "application/json")


@st.cache_data(show_spinner=False, max_entries=500)
def genome_positions(transcript_hgvs: str, kind: str, g1: int, g2: int, sequence: str, _reference) -> tuple[dict, str]:
    """hg19/hg38 positions of a variant, and a message when they cannot be found.

    NCBI places the variant from its name; when it cannot (intronic variants), the position is
    counted from a nearby coding base along the built-in reference and checked against the genome.
    """
    try:
        return links.genome_positions(transcript_hgvs), ""
    except links.LinkError as first:
        try:
            transcript = transcript_hgvs.split(":")[0]
            return links.genome_positions_from_reference(_reference, transcript, kind, g1, g2, sequence), ""
        except links.LinkError as second:
            return {}, f"{first}; {second}"


_KINDS = {DELETION: "deletion", INSERTION: "insertion", DUPLICATION: "duplication", DELINS: "delins"}


def franklin_html(variant, reference) -> str:
    """Franklin link (and genome positions) of a human variant, or the reason there is none."""
    if not variant.transcript_hgvs:
        return ""
    if isinstance(variant, Indel):
        kind, g1, g2, seq = _KINDS[variant.type], variant.g_index, variant.g_index2, variant.indel_seq
    else:
        kind, g1, g2, seq = "snv", variant.g_index, variant.g_index, variant.alt_char
    with st.spinner("Looking up the genome position at NCBI…"):
        positions, problem = genome_positions(variant.transcript_hgvs, kind, g1, g2, seq, reference)
    if "hg19" not in positions:
        return f' &nbsp;·&nbsp; <span style="color:#6b7a77">Franklin link not available: {problem or "no hg19 position"}</span>'
    out = (f' &nbsp;·&nbsp; <a href="{links.franklin_url(*positions["hg19"])}" target="_blank">'
           "Open this variant in Franklin ↗</a>")
    where = []
    for build in ("hg38", "hg19"):
        if build in positions:
            chromosome, position, ref, alt = positions[build]
            where.append(f"chr{chromosome}:{position:,} {coloured_bases(ref)}&gt;{coloured_bases(alt)} ({build})")
    if where:
        out += f'</div><div class="sub">Genome position: {" · ".join(where)}'
    return out


PEAK_HEIGHTS = [1.0, 1.5, 2.0, 3.0, 5.0, 8.0, 12.0]


def peak_height_control(key: str) -> float:
    """Slider that magnifies the peaks (for weak signals); returns the zoom factor."""
    return st.select_slider(
        "🔍 Peak height: drag to the right to make the peaks taller", PEAK_HEIGHTS, value=1.0,
        format_func=lambda x: f"{x:g}×", key=f"peak_height_{key}",
        help="Makes the peaks taller so that weak signals and small second peaks are easier to see. "
        "Tall peaks are cut off at the top. This changes the picture only, not the analysis.",
    )


def coloured_bases(bases: str) -> str:
    """Bases in the colours of the trace peaks (A green, C blue, G black, T red)."""
    return "".join(f'<span style="color:{BASE_COLOURS[b]};font-weight:600">{b}</span>' if b in BASE_COLOURS
                   else html.escape(b) for b in bases)


def coloured_hgvs(hgvs: str) -> str:
    """A variant name with its bases in the colours of the trace peaks (A green, C blue, G black, T red)."""
    import re

    if not hgvs.startswith(("c.", "g.", "n.", "m.")):
        return html.escape(hgvs)
    prefix, rest = hgvs[:2], hgvs[2:]
    return prefix + re.sub(r"[ACGT]", lambda m: f'<span style="color:{BASE_COLOURS[m.group(0)]}">{m.group(0)}</span>',
                           html.escape(rest))


def show_variant(result: Result, variant) -> None:
    also = variant.to_dict()["equivalent_expressions"]
    st.markdown(
        f'<div class="ss-variant"><div class="name">{coloured_hgvs(variant.hgvs)}'
        + (f' <span style="font-size:14px;font-weight:500;color:#5b6b68">· {variant.exon_intron}</span>' if variant.exon_intron else "")
        + '</div>'
        f'<div class="sub">Protein effect: <b>{variant.protein}</b>'
        + (f" · {variant.consequence}" if variant.consequence else "") + "</div>"
        + (f'<div class="sub">Genome position: {variant.genomic}</div>' if variant.genomic else "")
        + (f'<div class="sub">About {variant.variant_fraction:.0%} of the signal at this base carries the variant '
           "(rough estimate from peak heights)</div>" if variant.variant_fraction is not None and variant.zygosity == "hetero" else "")
        + (f'<div class="sub"><a href="{variant.clinvar_url}" target="_blank">Search for this variant in ClinVar ↗</a>'
           + franklin_html(variant, result.reference) + "</div>"
           if variant.clinvar_url else "")
        + f'<div class="sub" style="margin-top:8px">{variant_chips(variant)}</div>'
        + (f'<div class="sub" style="margin-top:8px">Can also be written as: {also}</div>' if also else "")
        + "</div>",
        unsafe_allow_html=True,
    )
    if variant.peak_shape == "not typical":
        st.error("**This double peak does not look like a real heterozygote.** It is more likely an artefact; do not "
                 "report it without repeating the sequencing or confirming it another way.  \n"
                 + "  \n".join("• " + n for n in variant.quality_notes))
    elif variant.quality == "poor":
        st.error("**Poor signal quality: do not report this variant without repeating the sequencing or confirming it "
                 "on the other strand.**  \n" + "  \n".join("• " + n for n in variant.quality_notes))
    elif variant.quality == "check":
        st.warning("**Check this variant in the trace before reporting it.**  \n" + "  \n".join("• " + n for n in variant.quality_notes))
    elif variant.quality_notes:
        st.caption("Note: " + "; ".join(variant.quality_notes))
    acmg_box(variant)
    # directly above the trace pictures, where it is looked for
    y_zoom = peak_height_control("variant")
    column = variant.alignment_index
    span = 1
    if isinstance(variant, Indel) and variant.zygosity == "homo":
        span = max(1, variant.g_index2 - variant.g_index + 1)
    hetero_indel = isinstance(variant, Indel) and variant.zygosity == "hetero"
    for label, trace, direction in (("Forward trace", result.fwd_trace, 1), ("Reverse trace", result.rev_trace, -1)):
        if trace is None:
            continue
        cmap = result.formatter.fwd_coordinate_map if direction == 1 else result.formatter.rev_coordinate_map
        base_number = variant.fwd_trace_index if direction == 1 else variant.rev_trace_index
        trace_char = variant.fwd_trace_char if direction == 1 else variant.rev_trace_char
        mapped = cmap.get(base_number)
        if mapped is None or base_number < 1 or base_number > trace.sequence_length:
            st.caption(f"{label}: does not reach this position.")
            continue
        if hetero_indel and trace_char in ("", GAP):
            st.caption(f"{label}: this heterozygous indel was not found in this trace.")
            continue
        if not hetero_indel and abs(mapped - column) > span + 1:
            st.caption(f"{label}: does not reach this position.")
            continue
        st.markdown(f"**{label}** · the variant is at the highlighted base")
        x = trace.base_calls[base_number - 1]
        fig = trace_figure(
            trace, x_range=window(trace, base_number),
            shade=[(x - 5, x + 5, "#f5c542")],
            hover=base_hover(result, direction),
            y_zoom=y_zoom, around_base=base_number,
        )
        st.plotly_chart(fig, width="stretch", key=f"varfig_{direction}", config={"scrollZoom": True, "displaylogo": False})


# ----------------------------------------------------------------------------- page


IDENTIFY_COLOUR = {"species": "#0f766e", "genus": "#b45309"}


def identification_details(sample, key: str) -> None:
    """Result of one sample: warnings, conclusion, known look-alike group and the best matches."""
    from sangerscope import identify, idreport

    result, query = sample.result, sample.query
    for note in (query.notes if query else []):
        st.warning(note, icon=":material/warning:")
    if sample.error or result is None:
        st.error(sample.error or "Not searched.")
        return
    colour = "#b45309" if query and query.possibly_mixed else IDENTIFY_COLOUR.get(result.level, "#8a1c1c")
    source = result.database + (f" · {result.database_info}" if result.database_info else "")
    st.markdown(
        f'<div class="ss-variant" style="border-left-color:{colour}"><div class="sub">{html.escape(source)}</div>'
        + (f'<div class="sub" style="color:#b45309;font-weight:600">Possibly a mixed sample: check the trace before '
           f'reporting this result.</div>' if query and query.possibly_mixed else "")
        + f'<div style="font-size:17px;font-weight:600;line-height:1.5;margin:4px 0">{html.escape(result.summary)}</div>'
        + (f'<div class="sub">{html.escape(result.genus_summary)}</div>' if result.genus_summary else "")
        + (f'<div class="sub">Searched: {html.escape(query.description)}</div>' if query else "")
        + (f'<div class="sub"><a href="{result.url}" target="_blank">Open the full result at NCBI ↗</a></div>'
           if result.url else "") + "</div>",
        unsafe_allow_html=True,
    )
    if result.group:
        st.info(f"**{result.group}** — {result.group_advice}", icon=":material/info:")
    if result.database.startswith("Bacteria"):
        st.caption("16S rRNA rule of thumb (CLSI MM18): ≥99% identity supports the species, ≥97% the genus. "
                   "Closely related species can share the same 16S sequence; a single read rarely separates strains.")
    if result.hits and result.level == "none":
        st.warning("**Only short chance matches.** The organisms below match just a small part of the read (see "
                   "“Query cover” and “Aligned bases”): these are not identifications.", icon=":material/report:")
    if result.hits:
        st.caption("Identity is measured over the aligned part of the read only, so it is shown (and meaningful) only "
                   f"when the match covers at least {identify.MEANINGFUL_COVER}% of the read; shorter matches show “—”.")
    if result.hits:
        st.dataframe(pd.DataFrame([
            {"Organism": h.species, "Identity (aligned part)": identify.identity_text(h), "Query cover": f"{h.coverage:.0f}%",
             "Aligned bases": identify.aligned_bases(h, result.query_length)}
            | ({"E-value": f"{h.evalue:.1e}"} if result.url else {})
            | {"Accession": h.url, "Description": h.title}
            for h in result.hits[:15]
        ]), width="stretch", hide_index=True, key=f"hits_{key}",
            column_config={"Accession": st.column_config.LinkColumn("Accession", display_text=r"nuccore/(.*)$")})
    if query and any(h.segment for h in result.hits) and \
            st.toggle("Show a distance tree of the best matches", key=f"tree_{key}",
                      help="Neighbour-joining tree of the sample and the best match of each species, from pairwise "
                           "differences in the region read. A quick picture from one gene, not a phylogenetic analysis."):
        from sangerscope import tree

        with st.spinner("Comparing the matches…"):
            data = tree.build(query.sequence, result.hits)
        if data is None:
            st.caption("Too few different species among the matches for a tree.")
        else:
            st.plotly_chart(tree.figure(data), width="stretch", key=f"treefig_{key}", config={"displaylogo": False})
            st.dataframe(pd.DataFrame(tree.closest_table(data)), width="stretch", hide_index=True, key=f"treetab_{key}")


def reference_set_panel(database: str) -> None:
    """Where the reference sequences of a search on this computer come from, with an update button."""
    from sangerscope import identify, localsearch

    collection = identify.DATABASES[database][1]
    if not localsearch.is_downloaded(collection):
        size = localsearch.SIZES[collection]
        st.caption(f"The first search downloads NCBI's reference sequences once ({size}).")
        return
    left, right = st.columns([4, 1], vertical_alignment="center")
    left.caption(f"Reference sequences: {localsearch.info_text(collection)}.")
    if right.button("Update", key=f"update_{collection}", icon=":material/refresh:", width="stretch",
                    help="Download the latest version of these reference sequences from NCBI."):
        bar = st.progress(0.0, text="Downloading from NCBI…")
        try:
            localsearch.download(collection, lambda f: bar.progress(min(1.0, f), text=f"Downloading from NCBI… {f:.0%}"))
        except identify.BlastError as ex:
            st.error(str(ex))
        bar.empty()
        st.rerun()


def identify_page() -> None:
    """Which organism does a sample come from? One or many samples, forward and reverse reads combined."""
    import io
    import zipfile

    from sangerscope import identify, idreport

    with st.container(border=True):
        card_title(1, "Trace files", "One or more .ab1 files, for example 16S rRNA, ITS, 28S or viral gene reads. "
                                     "Forward and reverse reads of a sample (…_F / …_R) are combined.")
        files = st.file_uploader("Trace files", type=["ab1", "abi"], accept_multiple_files=True,
                                 key=upload_key("identify_files"), label_visibility="collapsed")
        if files:
            remove_all_button(("identify_files",), ("identification",), "identify_remove_all")
    if not files:
        st.info("Add the trace file(s) of one sample, or of many samples at once, to identify the organism.")
        footer()
        return
    by_name = {f.name: f.getvalue() for f in files}
    pairs = pair_files(list(by_name))
    single = len(pairs) == 1
    trims: dict[str, tuple[int, int]] = {}
    with st.container(border=True):
        if single:
            card_title(2, "Check trimming and search", "Only good-quality bases should be searched.")
            pair = pairs[0]
            for label, name in (("Forward", pair.forward), ("Reverse", pair.reverse)):
                if name:
                    trim = trim_panel(f"{label} trace ({name})", f"identify_{label}", by_name[name])
                    if trim is None:
                        footer()
                        return
                    trims[name] = trim
        else:
            card_title(2, "Check the pairing and search", "Forward and reverse files are matched by their names; "
                                                           "the noisy ends are cut off automatically.")
            st.dataframe(pd.DataFrame([{"Sample": p.sample, "Forward": p.forward or "—", "Reverse": p.reverse or "—",
                                        "Note": p.note} for p in pairs]), width="stretch", hide_index=True)
        database = st.selectbox(
            "Database", list(identify.DATABASES), key="identify_database",
            help="16S rRNA (type strains) is best for bacteria; ITS, or 28S D1/D2 for yeasts, for fungi; RefSeq viral "
                 "genomes for viruses. These are searched on this computer. The two NCBI BLAST options search far more "
                 "sequences at NCBI, which can take minutes to hours when NCBI is busy.",
        )
        local = identify.is_local(database)
        if local:
            reference_set_panel(database)
            st.caption("The search runs on this computer; the sequences are not sent anywhere.")
        else:
            st.caption("The sequence is sent to NCBI BLAST (blast.ncbi.nlm.nih.gov). Unlike the rest of SangerScope, "
                       "this sends the sequence itself. A search takes minutes, or much longer when NCBI is busy.")

        def make_samples():
            samples = []
            for p in pairs:
                sample = idreport.Sample(p.sample, [n for n in (p.forward, p.reverse) if n])
                try:
                    reads = []
                    for label, name in (("Forward", p.forward), ("Reverse", p.reverse)):
                        if name:
                            raw = raw_trace(by_name[name])
                            reads.append(identify.read_trace(raw, trims.get(name) or raw.suggested_trim(), label, name))
                    sample.query = identify.build_query(reads)
                except identify.BlastError as ex:
                    sample.error = str(ex)
                except Exception:
                    sample.error = "The trace file could not be read. It must be an .ab1 file with base calls."
                samples.append(sample)
            return samples

        prepared = make_samples()
        if single and prepared[0].query:
            query = prepared[0].query
            st.caption(f"To be searched: {query.description}.")
            buttons = st.columns(2)
            buttons[0].download_button("Download the sequence (FASTA)", f">{prepared[0].name}\n{query.sequence}\n",
                                       f"{prepared[0].name}.fasta", "text/plain", width="stretch")
            buttons[1].link_button("Search on the NCBI BLAST website ↗", identify.web_search_url(query.sequence, database),
                                   width="stretch")
        elif not single:
            fasta = "".join(f">{p.name}\n{p.query.sequence}\n" for p in prepared if p.query)
            st.download_button("Download the sequences (FASTA)", fasta, "sequences.fasta", "text/plain")
        label = ("Search" if local else "Search NCBI BLAST") if single else f"Identify {len(pairs)} samples"
        search_clicked = st.button(label, type="primary", width="stretch")

    signature = (tuple(sorted((n, digest(d)) for n, d in by_name.items())), tuple(sorted(trims.items())), database)
    if search_clicked:
        box = st.empty()
        bar = st.empty()

        def progress(rid: str, waited: int, estimate: int) -> None:
            box.info(f"Searching NCBI BLAST (request {rid}): {waited // 60} min {waited % 60:02d} s so far, "
                     f"NCBI estimated {estimate} s. NCBI is checked once a minute.")

        def download_progress(fraction: float) -> None:
            bar.progress(min(1.0, fraction), text=f"Downloading NCBI's reference sequences (only once)… {fraction:.0%}")

        samples = prepared
        overall = st.progress(0.0) if not single else None
        for number, sample in enumerate(samples):
            if overall:
                overall.progress(number / len(samples), text=f"Identifying {sample.name} ({number + 1} of {len(samples)})…")
            if sample.error or not sample.query:
                continue
            try:
                with st.spinner("Searching…" if local else "Waiting for NCBI BLAST…"):
                    sample.result = identify.identify(sample.query.sequence, database, progress, download_progress)
            except identify.BlastError as ex:
                sample.error = str(ex)
                if not local:  # NCBI is busy or unreachable: do not send the other samples
                    for later in samples[number + 1:]:
                        later.error = later.error or "Not searched: " + str(ex).split(":")[0] + "."
                    break
            bar.empty()
        if overall:
            overall.empty()
        box.empty()
        st.session_state["identification"] = (signature, samples)

    stored = st.session_state.get("identification")
    if not (stored and stored[0] == signature):
        footer()
        return
    samples = stored[1]
    with st.container(border=True):
        card_title(3, "Result" if single else "Results")
        if single:
            shown = samples[0]
        else:
            found = sum(1 for s in samples if s.result and s.result.level == "species"
                        and not (s.query and s.query.possibly_mixed))
            tiles = [(len(samples), "samples"), (found, "species-level matches"),
                     (sum(1 for s in samples if s.query and s.query.notes), "with warnings"),
                     (sum(1 for s in samples if s.error), "not identified")]
            st.markdown(
                '<div class="ss-tiles">' + "".join(f'<div class="ss-tile"><div class="n">{n}</div><div class="l">{l}</div></div>'
                                                   for n, l in tiles) + "</div>",
                unsafe_allow_html=True,
            )
            table = pd.DataFrame([{
                "Sample": r["sample"], "Result": r["result"], "Best match": r["best_match"],
                "Identity": f"{r['identity']}%" if r["identity"] else "", "Query cover": f"{r['query_cover']}%" if r["query_cover"] else "",
                "Warnings": "⚠️" if r["warnings"] else "", "Known group": r["group"],
                "Cannot be told apart from": r["cannot_be_told_apart"],
            } for r in idreport.rows(samples)])
            st.caption("Click a row to see that sample's matches below.")
            picked = st.dataframe(table, width="stretch", hide_index=True, on_select="rerun", selection_mode="single-row",
                                  key=f"idtable_{abs(hash(signature)) % 10**8}")
            rows_selected = picked.selection.rows if picked and picked.selection else []
            shown = samples[rows_selected[0]] if rows_selected else samples[0]
            st.markdown(f"**Sample {html.escape(shown.name)}**")
        identification_details(shown, "single" if single else shown.name)

        st.divider()
        if single:
            c1, c2 = st.columns(2)
            sample_id = c1.text_input("Sample ID (printed on the report)", key="identify_sample_id", placeholder=shown.name)
            analyst = c2.text_input("Analyst (printed on the report)", key="identify_analyst")
        else:
            sample_id = ""
            analyst = st.text_input("Analyst (printed on the reports)", key="identify_analyst")
        if single:
            if sample_id:
                shown.name = sample_id
            report = idreport.to_pdf(shown, analyst)
            st.download_button("Download the report (PDF)", report,
                               f"{shown.name}_identification.pdf", "application/pdf", type="primary",
                               icon=":material/picture_as_pdf:", on_click=save_history,
                               args=("identify", [shown.name], database, idreport.rows([shown])[0]["result"] + ": "
                                     + (idreport.rows([shown])[0]["best_match"] or "-"),
                                     {f"{shown.name}_identification.pdf": report}, analyst))
        else:
            archive = io.BytesIO()
            with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED) as z:
                for sample in samples:
                    z.writestr(f"{sample.name}_identification.pdf", idreport.to_pdf(sample, analyst))
            d1, d2 = st.columns(2)
            table_text = idreport.to_tsv(samples)
            history_args = ("identify", [x.name for x in samples], database,
                            "; ".join(f"{r['sample']}: {r['best_match'] or r['result']}" for r in idreport.rows(samples))[:500],
                            {"identifications.tsv": table_text, "identification_reports.zip": archive.getvalue()}, analyst)
            d1.download_button("Download the table (TSV)", table_text, "identifications.tsv",
                               "text/tab-separated-values", width="stretch", icon=":material/table:",
                               on_click=save_history, args=history_args)
            d2.download_button("Download all reports (ZIP of PDFs)", archive.getvalue(), "identification_reports.zip",
                               "application/zip", width="stretch", icon=":material/folder_zip:",
                               on_click=save_history, args=history_args)
            from sangerscope import plate

            wells = {}
            for x in samples:
                level = "failed" if x.error else ("check" if (x.query and (x.query.notes or x.query.possibly_mixed))
                                                  or (x.result and x.result.level != "species") else "good")
                for name in x.files:
                    well = plate.well_of(name)
                    if well:
                        wells[well] = (level, f"{x.name}: {x.status}")
            if wells:
                with st.expander("Plate overview", icon=":material/grid_on:"):
                    st.plotly_chart(plate.figure(wells), width="stretch", key="identify_plate",
                                    config={"displaylogo": False})
    footer()


BATCH_STEPS = ["Choose the reference", "Add all trace files", "Check the pairing and run", "Review the results"]


def patient_of(sample: str) -> str:
    """Patient of an amplicon sample name: the part before the first _ or -."""
    import re

    return re.split(r"[_\-]", sample, maxsplit=1)[0] or sample


def batch_patients(batch: dict, reference: Reference) -> None:
    """Amplicons of the same patient together: all variants and the coding exons analysed."""
    from sangerscope.coverage import combined

    groups: dict[str, list[str]] = {}
    for row in batch["summary"]:
        groups.setdefault(patient_of(row["Sample"]), []).append(row["Sample"])
    table = []
    for patient, samples in groups.items():
        results = [batch["results"][s] for s in samples if s in batch["results"]]
        summary = combined(reference, results) if results else {"coding_total": 0, "coding_analysed": 0, "missing": []}
        variants = [f"{r['variant']} ({ZYGOSITY.get(r['zygosity'], r['zygosity']).lower()})"
                    for r in batch["rows"] if r["sample"] in samples]
        table.append({
            "Patient": patient, "Amplicons": len(samples), "Analysed": sum(1 for s in samples if s in batch["results"]),
            "Variants": ", ".join(dict.fromkeys(variants)) or "none",
            **({"Coding bases analysed": f"{summary['coding_analysed']:,} of {summary['coding_total']:,} "
                                         f"({100 * summary['coding_analysed'] / summary['coding_total']:.0f}%)",
                "Coding exons not fully analysed": ", ".join(summary["missing"]) or "none"}
               if summary["coding_total"] else {}),
        })
    st.dataframe(pd.DataFrame(table), width="stretch", hide_index=True)
    st.caption("A variant found in two overlapping amplicons is listed once. Coding exons not fully analysed need "
               "another amplicon; primers can be designed in “One sample” mode under the reference.")


def batch_page() -> None:
    """Many samples against one reference, forward and reverse files paired by file name."""
    import io
    import zipfile

    from sangerscope.analysis import analyze

    steps = st.empty()
    left, right = st.columns(2, gap="medium")
    with left, st.container(border=True):
        reference, custom = choose_reference()
        if reference is not None:
            st.success(f"Using {reference.name.removesuffix('.fasta')} ({len(reference.sequence):,} bases)")
    with right, st.container(border=True):
        card_title(2, "Trace files", "Add the .ab1 files of all samples at once. All are compared with the same reference.")
        files = st.file_uploader("Trace files", type=["ab1", "abi"], accept_multiple_files=True,
                                 key=upload_key("batch_files"), label_visibility="collapsed")
        if files:
            remove_all_button(("batch_files",), ("batch",), "batch_remove_all")
    if reference is None or not files:
        with steps:
            stepper(1 if reference is None else 2, BATCH_STEPS)
        st.info("Choose the reference on the left and add the trace files of all samples on the right.")
        footer()
        return

    by_name = {f.name: f for f in files}
    pairs = pair_files(list(by_name))
    with st.container(border=True):
        card_title(3, "Check the pairing and run", "Forward and reverse files are matched by their names (…_F / …_R, Fwd / Rev).")
        st.dataframe(
            pd.DataFrame([{"Sample": p.sample, "Forward": p.forward or "—", "Reverse": p.reverse or "—", "Note": p.note} for p in pairs]),
            width="stretch", hide_index=True,
        )
        st.caption(
            "The noisy ends are cut off automatically here. A sample marked “trimming needs review” may hide a "
            "heterozygous insertion or deletion: open it as one sample to check."
        )
        wanted = known_variants_input("batch_known_variants")
        grouped = st.checkbox(
            "Several amplicons per patient: combine the samples whose names start the same (up to the first _ or -)",
            key="batch_group",
            help="For example P01_ex2_F.ab1, P01_ex3_F.ab1 and P01_ex4_F.ab1 are three amplicons of patient P01. The "
                 "results then also show, per patient, all variants and how much of the coding sequence was analysed.",
        )
        settings = advanced_settings(custom)
        run_clicked = st.button(f"Analyse {len(pairs)} sample{'s' if len(pairs) != 1 else ''}", type="primary", width="stretch")

    signature = (
        reference.name, tuple(reference.cdna_start or []), tuple(sorted((n, digest(f.getvalue())) for n, f in by_name.items())),
        settings.second_peak_cutoff, settings.gap_open_penalty, settings.delins_cutoff, settings.first_number,
        tuple(wanted),
    )
    if run_clicked:
        from sangerscope.coverage import check_known, coverage

        from sangerscope import resistance

        summary, rows, reports, results, known_rows, wells = [], [], {}, {}, [], {}
        resistance_note = resistance.catalogue_note(reference)
        progress = st.progress(0.0, text="Starting…")
        for i, pair in enumerate(pairs):
            progress.progress(i / len(pairs), text=f"Analysing {pair.sample} ({i + 1} of {len(pairs)})…")
            fwd = by_name[pair.forward].getvalue() if pair.forward else None
            rev = by_name[pair.reverse].getvalue() if pair.reverse else None
            review = False
            for data in (fwd, rev):
                if data is None:
                    continue
                try:
                    raw = raw_trace(data)
                    review = review or not raw.trim_is_unremarkable(*raw.suggested_trim(), DEFAULT_TRIM_WITHOUT_CONFIRM)
                except Exception:
                    pass
            from sangerscope import plate

            def mark_wells(level: str, text: str) -> None:
                for name in (pair.forward, pair.reverse):
                    well = plate.well_of(name) if name else None
                    if well:
                        wells[well] = (level, f"{pair.sample} ({name}): {text}")

            try:
                result = analyze(reference, fwd, rev, settings)
            except AnalysisError as ex:
                summary.append({"Sample": pair.sample, "Status": "❌ " + str(ex).splitlines()[0], "Variants": None, "To check": None, "Trace quality": ""})
                mark_wells("failed", str(ex).splitlines()[0])
                continue
            notes = [m.splitlines()[0] for m in result.messages]
            if review:
                notes.append("trimming needs review")
            worst = max((q.level for q in result.trace_quality), key=lambda x: ["good", "check", "poor"].index(x), default="good")
            cov = coverage(result)
            known = check_known(result, wanted) if wanted else []
            hits = resistance_hits(result)
            resistant = {h.variant: h for h in hits}
            summary.append({
                "Sample": pair.sample,
                "Status": "✅ analysed" + (" · " + " · ".join(notes) if notes else ""),
                "Variants": len(result.variants),
                "To check": sum(1 for v in result.variants if v.quality != "good"),
                "Trace quality": QUALITY[worst],
                "Analysed": ", ".join(f"{a} to {b}" for a, b, _ in cov.ranges) or "—",
                **({"Coding bases analysed": f"{cov.coding_analysed:,} of {cov.coding_total:,}"} if cov.coding_total else {}),
                **({"Resistance": "; ".join(f"{h.protein} ({h.drug})" for h in hits) or "none found"}
                   if resistance_note else {}),
                **{f"{c.variant}": KNOWN_ICON.get(c.status, c.label) for c in known},
            })
            for call in known:
                known_rows.append({"Sample": pair.sample, "Variant": call.variant,
                                   "Result": KNOWN_ICON.get(call.status, call.label), "Details": call.detail})
            mark_wells(worst, f"{len(result.variants)} variant(s), trace quality {worst}")
            if acmg.human_transcript(reference):
                try:
                    exons.annotate(result)
                except Exception:
                    pass
                message = score_acmg(result)
                if message:
                    summary[-1]["Status"] += " · ACMG not available"
            for index, v in enumerate(result.variants):
                rows.append({"sample": pair.sample, "_index": index, **v.to_dict(),
                             "resistance": f"{resistant[v.hgvs].drug} ({resistant[v.hgvs].level})" if v.hgvs in resistant else ""})
            reports[pair.sample] = to_pdf_report(result, pair.forward or "", pair.reverse or "", pair.sample,
                                                 known=known, resistance=hits)
            results[pair.sample] = result  # kept so that the peaks of any variant can be shown
        progress.empty()
        st.session_state["batch"] = {"signature": signature, "summary": summary, "rows": rows, "reports": reports,
                                     "results": results, "known": known_rows, "wells": wells}

    batch = st.session_state.get("batch")
    current = batch is not None and batch["signature"] == signature
    with steps:
        stepper(4 if current else 3, BATCH_STEPS)
    if batch is not None and not current:
        st.warning("You changed the files or settings since the last analysis. Press the button to update the results.")
    elif current:
        with st.container(border=True):
            card_title(4, "Results")
            rows = batch["rows"]
            failed = sum(1 for r in batch["summary"] if r["Variants"] is None)
            tiles = [
                (len(batch["summary"]) - failed, "samples analysed"),
                (failed, "could not be analysed"),
                (len(rows), "variants found"),
                (sum(1 for r in rows if r["quality"] != "good"), "to check (signal quality)"),
            ]
            st.markdown(
                '<div class="ss-tiles">' + "".join(f'<div class="ss-tile"><div class="n">{n}</div><div class="l">{l}</div></div>' for n, l in tiles) + "</div>",
                unsafe_allow_html=True,
            )
            tab_names = ["All variants", "Samples"] + (["Known variants"] if batch.get("known") else []) \
                + (["Per patient"] if st.session_state.get("batch_group") else []) \
                + (["Plate"] if batch.get("wells") else []) + ["Download"]
            batch_tabs = dict(zip(tab_names, st.tabs(tab_names)))
            all_variants, by_sample, downloads = batch_tabs["All variants"], batch_tabs["Samples"], batch_tabs["Download"]
            with by_sample:
                st.dataframe(pd.DataFrame(batch["summary"]), width="stretch", hide_index=True)
            if "Known variants" in batch_tabs:
                with batch_tabs["Known variants"]:
                    known_df = pd.DataFrame(batch["known"])
                    st.dataframe(known_df.pivot_table(index="Sample", columns="Variant", values="Result", aggfunc="first")
                                 .reset_index(), width="stretch", hide_index=True)
                    with st.expander("Details per sample"):
                        st.dataframe(known_df, width="stretch", hide_index=True)
            if "Per patient" in batch_tabs:
                with batch_tabs["Per patient"]:
                    batch_patients(batch, reference)
            if "Plate" in batch_tabs:
                with batch_tabs["Plate"]:
                    from sangerscope import plate

                    st.plotly_chart(plate.figure(batch["wells"]), width="stretch", key="batch_plate",
                                    config={"displaylogo": False})
                    st.caption("The well of each trace file is read from its name (for example …_A01.ab1). Colour: the "
                               "worst trace quality of the sample; grey: could not be analysed.")
            with all_variants:
                poor = sum(1 for r in rows if r["quality"] == "poor")
                show_poor = st.toggle(f"Show the {poor} variant(s) with poor signal quality", value=True, key="batch_show_poor") if poor else True
                listed = [r for r in rows if show_poor or r["quality"] != "poor"]
                if not listed:
                    st.info("No variants to show.")
                else:
                    batch_table = pd.DataFrame([
                            {
                                "Sample": r["sample"],
                                **({"Exon/intron": r["exon_intron"] or "—"} if any(x["exon_intron"] for x in listed) else {}),
                                "Variant": r["variant"], "Protein effect": r["protein"],
                                "Effect type": r["consequence"], "Zygosity": ZYGOSITY.get(r["zygosity"], r["zygosity"]),
                                "Signal quality": QUALITY[r["quality"]], "Peak shape": PEAK_SHAPE.get(r["peak_shape"], ""),
                                **({"ACMG (automated)": clinical_flag(acmg_parts(r["acmg_automated"])[0]),
                                    "ACMG points": acmg_parts(r["acmg_automated"])[1], "ClinVar": clinical_flag(r["clinvar"] or "—")}
                                   if any(x["acmg_automated"] for x in listed) else {}),
                                "Found in": FOUND_IN.get(r["detected_in"], r["detected_in"]),
                                **({"Resistance": r.get("resistance") or "—"} if any(x.get("resistance") for x in listed) else {}),
                            }
                            for r in listed
                        ])
                    mask = table_filters(batch_table, f"batch_{abs(hash(str(batch['signature']))) % 10**8}")
                    batch_table = batch_table[mask].reset_index(drop=True)
                    refs_shown = [(r["sample"], r["_index"]) for r, keep in zip(listed, mask) if keep]
                    if not refs_shown:
                        st.info("No variant passes the filters. Tick more values above the table.")
                    else:
                        st.caption("Click a row to see that variant's peaks below.")
                        # the table key follows the rows shown, so a selection never outlives a filter change
                        rows_id = abs(hash(tuple(refs_shown))) % 10**8
                        event = st.dataframe(batch_table, width="stretch", hide_index=True, on_select="rerun",
                                             selection_mode="single-row", key=f"batch_variant_table_{rows_id}")
                        picked = event.selection.rows if event and event.selection else []
                        if picked and picked[0] < len(refs_shown):
                            sample, index = refs_shown[picked[0]]
                            sample_result = batch.get("results", {}).get(sample)
                            if sample_result is not None and index < len(sample_result.variants):
                                st.markdown(f"**Sample {sample}**")
                                show_variant(sample_result, sample_result.variants[index])
            with downloads:
                import csv

                out = io.StringIO()
                writer = csv.DictWriter(out, fieldnames=["sample"] + COLUMNS, delimiter="\t", lineterminator="\n", extrasaction="ignore")
                writer.writeheader()
                writer.writerows(rows)
                archive = io.BytesIO()
                with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED) as z:
                    for sample, pdf in batch["reports"].items():
                        z.writestr(f"{sample}_report.pdf", pdf)
                c1, c2 = st.columns(2)
                with c1:
                    st.markdown("**All variants in one table**  \nOne row per variant, with the sample name, for Excel.")
                    samples_done = [r["Sample"] for r in batch["summary"]]
                    history_args = ("batch", samples_done, reference.name,
                                    f"{len(samples_done)} samples, {len(rows)} variants",
                                    {"sangerscope_batch_variants.tsv": out.getvalue(),
                                     "sangerscope_batch_reports.zip": archive.getvalue()})
                    st.download_button("Download table (TSV)", out.getvalue(), "sangerscope_batch_variants.tsv",
                                       "text/tab-separated-values", type="primary", on_click=save_history, args=history_args)
                with c2:
                    st.markdown("**One report per sample**  \nA zip file with a PDF report for every analysed sample.")
                    st.download_button("Download reports (ZIP)", archive.getvalue(), "sangerscope_batch_reports.zip",
                                       "application/zip", on_click=save_history, args=history_args)
    footer()


def crispr_page() -> None:
    """Editing efficiency and indel spectrum of CRISPR-edited samples against an unedited control."""
    from sangerscope import crispr

    with st.container(border=True):
        card_title(1, "Traces and guide", "The trace of the unedited control and of one or more edited samples, read with "
                                          "the same primer, and the guide sequence.")
        c1, c2 = st.columns(2)
        control_file = c1.file_uploader("Control (unedited) trace", type=["ab1", "abi"], key=upload_key("crispr_control"))
        edited_files = c2.file_uploader("Edited trace(s)", type=["ab1", "abi"], accept_multiple_files=True,
                                        key=upload_key("crispr_edited"))
        if control_file or edited_files:
            remove_all_button(("crispr_control", "crispr_edited"), ("crispr",), "crispr_remove_all")
        guide = st.text_input("Guide sequence (protospacer, 5'→3', without the PAM)", key="crispr_guide",
                              placeholder="for example GAGTCCGAGCAGAAGAAGAA")
        with st.expander("Settings (the defaults suit SpCas9)"):
            s1, s2, s3 = st.columns(3)
            cut_offset = s1.number_input("Cut after base of the guide", 1, 30, 17, key="crispr_cut",
                                         help="SpCas9 cuts 3 bases before the PAM, that is after base 17 of a 20-base guide.")
            max_indel = s2.slider("Largest indel searched", 2, 30, 10, key="crispr_max")
            window = s3.slider("Decomposition window (bases)", 40, 300, 100, 10, key="crispr_window")
        run = st.button("Analyse editing", type="primary", width="stretch",
                        disabled=not (control_file and edited_files and guide))
    if not (control_file and edited_files):
        st.info("Add the control trace, the edited trace(s) and the guide sequence.")
        footer()
        return
    signature = (digest(control_file.getvalue()), tuple(digest(f.getvalue()) for f in edited_files), guide, cut_offset,
                 max_indel, window)
    if run:
        settings = crispr.Settings(cut_offset=int(cut_offset), max_indel=int(max_indel), window_length=int(window))
        rows = []
        try:
            control = raw_trace(control_file.getvalue())
        except Exception:
            st.error("The control trace could not be read.")
            footer()
            return
        for f in edited_files:
            try:
                rows.append((f.name, crispr.analyse(control, raw_trace(f.getvalue()), guide, settings), ""))
            except crispr.CrisprError as ex:
                rows.append((f.name, None, str(ex)))
            except Exception:
                rows.append((f.name, None, "The trace file could not be read."))
        st.session_state["crispr"] = (signature, rows)
    stored = st.session_state.get("crispr")
    if not (stored and stored[0] == signature):
        footer()
        return
    rows = stored[1]
    with st.container(border=True):
        card_title(2, "Results")
        table = pd.DataFrame([{
            "Edited sample": name, "Editing efficiency": f"{100 * r.efficiency:.1f}%" if r else "",
            "R²": f"{r.r_squared:.2f}" if r else "",
            "Main indels": ", ".join(f"{crispr.size_label(sz)} {100 * f:.0f}%" for sz, f in r.components[:4]) if r else error,
        } for name, r, error in rows])
        picked = st.dataframe(table, width="stretch", hide_index=True, on_select="rerun", selection_mode="single-row",
                              key=f"crispr_table_{abs(hash(signature)) % 10**8}") if len(rows) > 1 else None
        index = picked.selection.rows[0] if picked and picked.selection and picked.selection.rows else 0
        name, result, error = rows[index]
        if len(rows) == 1:
            st.dataframe(table, width="stretch", hide_index=True)
        if result is None:
            st.error(f"{name}: {error}")
        else:
            for note in result.notes:
                st.warning(note)
            st.markdown(
                '<div class="ss-tiles">' + "".join(f'<div class="ss-tile"><div class="n">{n}</div><div class="l">{l}</div></div>'
                                                   for n, l in [(f"{100 * result.efficiency:.1f}%", "editing efficiency"),
                                                                (f"{100 * (1 - result.efficiency):.1f}%", "unchanged"),
                                                                (f"{result.r_squared:.2f}", "R² of the fit")]) + "</div>",
                unsafe_allow_html=True,
            )
            bars = go.Figure(go.Bar(
                x=result.sizes, y=[100 * f for f in result.fractions],
                marker_color=["#64748b" if sz == 0 else "#0f766e" for sz in result.sizes],
                text=[f"{100 * f:.0f}%" if f >= 0.01 else "" for f in result.fractions], textposition="outside",
                hovertemplate="%{x:+d}: %{y:.1f}%<extra></extra>",
            ))
            bars.update_layout(height=300, margin=dict(l=10, r=10, t=20, b=40), xaxis_title="Indel size (bases)",
                               yaxis_title="Share of sequences (%)", plot_bgcolor="rgba(0,0,0,0)")
            bars.update_xaxes(dtick=1)
            st.plotly_chart(bars, width="stretch", key="crispr_bars", config={"displaylogo": False})
            if result.inserted_base:
                st.caption(f"Most likely inserted base of the +1 insertion: **{result.inserted_base}**.")
            positions = list(range(result.aberrant_start + 1, result.aberrant_start + len(result.aberrant_control) + 1))
            aberrant = go.Figure()
            aberrant.add_trace(go.Scatter(x=positions, y=[100 * v for v in result.aberrant_control], name="Control",
                                          line=dict(color="#64748b", width=1)))
            aberrant.add_trace(go.Scatter(x=positions, y=[100 * v for v in result.aberrant_edited], name="Edited",
                                          line=dict(color="#0f766e", width=1.5)))
            aberrant.add_vline(x=result.cut + 0.5, line_dash="dash", line_color="#dc2626",
                               annotation_text="cut", annotation_position="top")
            aberrant.update_layout(height=260, margin=dict(l=10, r=10, t=20, b=40), xaxis_title="Base of the read",
                                   yaxis_title="Aberrant signal (%)", plot_bgcolor="rgba(0,0,0,0)",
                                   legend=dict(orientation="h", y=1.12))
            st.markdown("**Aberrant signal along the read** — the share of the signal that does not match the control "
                        "base; it should rise after the cut site in an edited sample.")
            st.plotly_chart(aberrant, width="stretch", key="crispr_aberrant", config={"displaylogo": False})
            st.caption(f"Guide found on the {'forward' if result.strand == 1 else 'reverse'} strand of the read; cut after "
                       f"base {result.cut} of the control read. Decomposition window: bases {result.window[0] + 1} to "
                       f"{result.window[1]}. Method: TIDE (Brinkman et al. 2014).")
        st.divider()
        analyst = st.text_input("Analyst (printed on the reports)", key="crispr_analyst")
        tsv = crispr.to_tsv(rows)
        files = {"crispr_editing.tsv": tsv}
        for n, r, _ in rows:
            if r is not None:
                files[f"{Path(n).stem}_crispr.pdf"] = crispr.to_pdf(n, control_file.name, r, analyst)
        history_args = ("crispr", [n for n, _, _ in rows], f"guide {guide}",
                        "; ".join(f"{n}: {100 * r.efficiency:.0f}%" if r else f"{n}: not analysed" for n, r, _ in rows)[:500],
                        files, analyst)
        d1, d2 = st.columns(2)
        d1.download_button("Download the table (TSV)", tsv, "crispr_editing.tsv", "text/tab-separated-values",
                           width="stretch", on_click=save_history, args=history_args)
        if result is not None:
            d2.download_button("Download the report of this sample (PDF)", files[f"{Path(name).stem}_crispr.pdf"],
                               f"{Path(name).stem}_crispr.pdf", "application/pdf", type="primary", width="stretch",
                               on_click=save_history, args=history_args)
    footer()


def history_page() -> None:
    """Earlier analyses on this computer: search, look at and download the reports issued."""
    from sangerscope import history

    with st.container(border=True):
        card_title(1, "History", "Every report or table downloaded is kept here with the date, the computer account "
                                 "and the analyst.")
        if not history.enabled():
            st.info("The history is switched off in the lab settings.")
        c1, c2 = st.columns([3, 1])
        text = c1.text_input("Search (sample, reference, analyst, result, date)", key="history_search")
        kinds = {"": "All"} | history.KINDS
        kind = c2.selectbox("Kind", list(kinds), format_func=lambda k: kinds[k], key="history_kind")
        found = history.search(text, kind)
        if not found:
            st.caption("Nothing found." if text or kind else "Nothing has been saved yet.")
            footer()
            return
        table = pd.DataFrame([{
            "Date": r.time.replace("T", " "), "Kind": history.KINDS.get(r.kind, r.kind), "Samples": ", ".join(r.samples)[:80],
            "Reference / database": r.reference, "Result": r.summary[:120], "Analyst": r.analyst, "Account": r.user,
        } for r in found])
        event = st.dataframe(table, width="stretch", hide_index=True, on_select="rerun", selection_mode="single-row",
                             key=f"history_table_{len(found)}_{abs(hash(text + kind)) % 10**6}")
        rows = event.selection.rows if event and event.selection else []
        if not rows:
            st.caption("Click a row to open it.")
            footer()
            return
        record = found[rows[0]]
        st.markdown(f"**{history.KINDS.get(record.kind, record.kind)} · {record.time.replace('T', ' ')}**  \n"
                    f"{record.summary}  \nSamples: {', '.join(record.samples)} · {record.reference} · "
                    f"analyst {record.analyst or '—'} · account {record.user or '—'} · {record.software}")
        columns = st.columns(max(1, len(record.files)))
        for column, name in zip(columns, record.files):
            mime = "application/pdf" if name.endswith(".pdf") else ("application/zip" if name.endswith(".zip")
                                                                    else "text/tab-separated-values")
            try:
                column.download_button(name, history.read_file(record, name), name, mime, key=f"hist_{record.id}_{name}",
                                       width="stretch")
            except OSError:
                column.caption(f"{name}: missing")
        with st.popover("Delete this entry", icon=":material/delete:"):
            st.write("The entry and its files are removed from this computer.")
            if st.button("Delete", key=f"hist_delete_{record.id}", type="primary"):
                history.delete(record)
                st.rerun()
    footer()


def settings_page() -> None:
    """The laboratory's report layout and the history switch."""
    from sangerscope import labsettings

    current = labsettings.load()
    with st.container(border=True):
        card_title(1, "Report layout", "Printed at the top and the end of every PDF report.")
        with st.form("lab_settings"):
            lab_name = st.text_input("Laboratory name", current["lab_name"])
            address = st.text_area("Address and contact (one line each)", current["address"], height=90)
            title = st.text_input("Report title (empty: “SangerScope report”)", current["report_title"])
            header_note = st.text_input("Note under the title (for example the accreditation number)", current["header_note"])
            footer_note = st.text_area("Note at the end of every report", current["footer_note"], height=70)
            show_signatures = st.checkbox("Print sign-off lines at the end", current["show_signatures"])
            signatures = st.text_area("Sign-off lines (one per line)", current["signatures"], height=70)
            keep_history = st.checkbox("Keep the reports downloaded in the history on this computer", current["keep_history"])
            logo = st.file_uploader("Laboratory logo (PNG or JPEG; printed top right)", type=["png", "jpg", "jpeg"])
            remove_logo = st.checkbox("Remove the current logo", False) if labsettings.logo_path() else False
            if st.form_submit_button("Save", type="primary"):
                labsettings.save({"lab_name": lab_name, "address": address, "report_title": title,
                                  "header_note": header_note, "footer_note": footer_note, "signatures": signatures,
                                  "show_signatures": show_signatures, "keep_history": keep_history})
                if logo is not None:
                    labsettings.save_logo(logo.getvalue(), logo.name)
                elif remove_logo:
                    labsettings.save_logo(None)
                st.success("Saved. New reports use these settings.")
        logo_path = labsettings.logo_path()
        if logo_path:
            st.image(str(logo_path), width=160, caption="Current logo")
        st.caption(f"Saved in {labsettings.home_dir()}. Copy the files lab_settings.json and lab_logo.* to other "
                   "computers to use the same layout there.")
    footer()


def footer() -> None:
    with st.expander("Terms of use"):
        candidates = [Path.cwd() / "Terms_of_use.txt", Path(__file__).resolve().parent.parent / "Terms_of_use.txt"]
        terms = next((p for p in candidates if p.is_file()), None)
        st.text(terms.read_text(errors="replace") if terms else "Results require interpretation by an expert in the field.")
    newest = latest_release()
    if newest and _version_tuple(newest) > _version_tuple(__version__):
        st.info(
            f"A newer version of SangerScope ({newest}) is available. "
            "[Download it here](https://github.com/alrafaykhan/SangerScope/releases/latest)."
        )
    st.markdown(
        f'<div class="ss-foot">SangerScope {__version__} · runs on this computer; your files are not sent anywhere · '
        "results need interpretation by a qualified expert"
        '<br>Bug reports and suggestions: <a href="mailto:alrafaykhan@gmail.com">alrafaykhan@gmail.com</a>'
        f"<br>{COPYRIGHT}</div>",
        unsafe_allow_html=True,
    )


def main() -> None:
    from sangerscope import lifetime

    lifetime.start_if_requested()
    hero()
    mode = st.radio(
        "Mode", ["One sample", "Many samples (batch)", "Identify organism", "CRISPR editing", "History", "Lab settings"],
        horizontal=True, label_visibility="collapsed", key="mode",
    )
    pages = {"Many samples (batch)": batch_page, "Identify organism": identify_page, "CRISPR editing": crispr_page,
             "History": history_page, "Lab settings": settings_page}
    if mode in pages:
        pages[mode]()
        return
    steps = st.empty()

    left, right = st.columns(2, gap="medium")
    with left, st.container(border=True):
        reference, custom = choose_reference()
        if reference is not None:
            detail = f" · {reference.description.split(' | source=')[0]}" if reference.description else ""
            st.success(f"Using {reference.name.removesuffix('.fasta')} ({len(reference.sequence):,} bases){detail}")
            if reference.cdna_start:
                with st.expander("Design PCR / sequencing primers for this reference", icon=":material/biotech:"):
                    primer_panel(reference)
    with right, st.container(border=True):
        card_title(2, "Trace files", "The .ab1 files from the sequencer. One is enough; two confirm each other.")
        c1, c2 = st.columns(2)
        fwd_file = c1.file_uploader("Forward trace", type=["ab1", "abi"], key=upload_key("fwd"))
        rev_file = c2.file_uploader("Reverse trace", type=["ab1", "abi"], key=upload_key("rev"))
        if fwd_file or rev_file:
            remove_all_button(("fwd", "rev"), ("result", "signature", "known_calls", "shown_variants"),
                              "single_remove_all")

    have_traces = fwd_file is not None or rev_file is not None
    if reference is None or not have_traces:
        with steps:
            stepper(1 if reference is None else 2)
        if reference is None and not have_traces:
            st.info("Start by choosing a reference on the left (human genes by name; any other organism comes from NCBI), then add your trace files on the right.")
        elif reference is None:
            st.info("Now choose the reference on the left.")
        else:
            st.info("Now add a forward and/or a reverse trace file on the right.")
        footer()
        return

    with st.container(border=True):
        card_title(3, "Check trimming and run", "The noisy ends of each trace are cut off before the analysis.")
        fwd_trim = trim_panel("Forward trace", "fwd", fwd_file.getvalue()) if fwd_file else None
        rev_trim = trim_panel("Reverse trace", "rev", rev_file.getvalue()) if rev_file else None
        settings = advanced_settings(custom)
        ready = not ((fwd_file and fwd_trim is None) or (rev_file and rev_trim is None))
        run_clicked = st.button("Find variants", type="primary", width="stretch", disabled=not ready)

    signature = (
        reference.name, tuple(reference.cdna_start or []),
        digest(fwd_file.getvalue()) if fwd_file else None, digest(rev_file.getvalue()) if rev_file else None,
        fwd_trim, rev_trim, settings.second_peak_cutoff, settings.gap_open_penalty, settings.delins_cutoff, settings.first_number,
    )
    if run_clicked and ready:
        try:
            with st.spinner("Aligning the traces and looking for variants…"):
                fwd = load_trace(fwd_file.getvalue(), settings, False, fwd_trim) if fwd_file else None
                rev = load_trace(rev_file.getvalue(), settings, True, rev_trim) if rev_file else None
                st.session_state["result"] = Analysis(reference, fwd, rev, settings).run()
            if acmg.human_transcript(reference):
                with st.spinner("Looking up exon numbers and the ACMG classification (GeneBe, gnomAD)…"):
                    try:
                        exons.annotate(st.session_state["result"])
                    except Exception:
                        pass
                    st.session_state["acmg_message"] = score_acmg(st.session_state["result"])
            else:
                st.session_state["acmg_message"] = ""
            st.session_state["signature"] = signature
            st.session_state["names"] = (fwd_file.name if fwd_file else "", rev_file.name if rev_file else "")
        except AnalysisError as ex:
            st.session_state.pop("result", None)
            with steps:
                stepper(3)
            st.error(str(ex).replace("\n", "  \n"))
            footer()
            return

    result = st.session_state.get("result")
    current = result is not None and st.session_state.get("signature") == signature
    with steps:
        stepper(4 if current else 3)
    if result is not None and not current:
        st.warning("You changed the files or settings since the last analysis. Press “Find variants” to update the results.")
    elif current:
        with st.container(border=True):
            card_title(4, "Results")
            show_results(result, *st.session_state.get("names", ("", "")))
    footer()


main()
