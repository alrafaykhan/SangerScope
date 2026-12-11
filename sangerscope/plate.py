"""Plate overview: the wells of a 96- or 384-well sequencing plate, coloured by result.

The well is read from the trace file name, where sequencers write it (for
example P01_F_A01.ab1, sample-R_H12_003.ab1). Files without a well are left out.
"""

from __future__ import annotations

import re

_WELL = re.compile(r"(?:^|[_\-. ])([A-Pa-p])(0?[1-9]|1\d|2[0-4])(?=[_\-. ]|$)")

LEVEL_COLOURS = {"good": "#16a34a", "check": "#eab308", "poor": "#dc2626", "failed": "#6b7280"}
LEVEL_NAMES = {"good": "Good", "check": "Check", "poor": "Poor", "failed": "Not analysed"}


def well_of(filename: str) -> str | None:
    """'A01' from a trace file name, or None."""
    stem = re.sub(r"\.(ab1|abi)$", "", filename, flags=re.IGNORECASE)
    matches = list(_WELL.finditer(stem))
    if not matches:
        return None
    match = matches[-1]
    return f"{match.group(1).upper()}{int(match.group(2)):02d}"


def figure(wells: dict[str, tuple[str, str]]):
    """Plotly figure of a plate. `wells` maps 'A01' to (level, hover text); level is a key of LEVEL_COLOURS."""
    import plotly.graph_objects as go

    big = any(w[0] > "H" or int(w[1:]) > 12 for w in wells)
    rows = "ABCDEFGHIJKLMNOP" if big else "ABCDEFGH"
    columns = 24 if big else 12
    fig = go.Figure()
    xs, ys, texts = [], [], []
    for r in rows:
        for c in range(1, columns + 1):
            xs.append(c)
            ys.append(r)
            texts.append(f"{r}{c:02d}: empty")
    fig.add_trace(go.Scatter(x=xs, y=ys, mode="markers", hovertext=texts, hoverinfo="text", showlegend=False,
                             marker=dict(size=18 if not big else 11, color="rgba(0,0,0,0)",
                                         line=dict(color="#cbd5e1", width=1))))
    for level, colour in LEVEL_COLOURS.items():
        picked = [(w, text) for w, (lvl, text) in wells.items() if lvl == level]
        if not picked:
            continue
        fig.add_trace(go.Scatter(
            x=[int(w[1:]) for w, _ in picked], y=[w[0] for w, _ in picked], mode="markers",
            name=f"{LEVEL_NAMES[level]} ({len(picked)})", hovertext=[f"{w}: {t}" for w, t in picked], hoverinfo="text",
            marker=dict(size=18 if not big else 11, color=colour, line=dict(color="white", width=1)),
        ))
    fig.update_xaxes(tickmode="array", tickvals=list(range(1, columns + 1)), side="top", range=[0.4, columns + 0.6],
                     showgrid=False, zeroline=False, fixedrange=True)
    fig.update_yaxes(categoryorder="array", categoryarray=list(reversed(rows)), showgrid=False, zeroline=False,
                     fixedrange=True)
    fig.update_layout(height=60 + 34 * len(rows) if not big else 60 + 22 * len(rows), margin=dict(l=10, r=10, t=30, b=10),
                      legend=dict(orientation="h", y=-0.08), plot_bgcolor="rgba(0,0,0,0)", paper_bgcolor="rgba(0,0,0,0)")
    return fig
