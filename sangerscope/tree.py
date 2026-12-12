"""Distance tree of a read and its best matches.

The read and the aligned part of the best-matching reference of each species
are compared pairwise (global alignment; distance = share of differing
positions, gaps counted), and a neighbour-joining tree is built from the
distances and rooted at its midpoint. It shows at a glance how close the
sample is to each candidate and which candidates group together. It is a
quick picture from one gene, not a phylogenetic analysis.
"""

from __future__ import annotations

from dataclasses import dataclass

MAX_SPECIES = 12


@dataclass
class TreeData:
    names: list[str]
    matrix: list[list[float]]
    tree: object  # Bio.Phylo tree


def _distance(aligner, a: str, b: str) -> float:
    alignment = aligner.align(a, b)[0]
    columns = same = 0
    i = j = 0
    for (a0, a1), (b0, b1) in zip(*alignment.aligned):
        gap = max(a0 - i, b0 - j) if columns else 0  # leading end gaps are not differences
        columns += gap
        same += sum(x == y for x, y in zip(a[a0:a1], b[b0:b1]))
        columns += a1 - a0
        i, j = a1, b1
    return 1.0 - same / columns if columns else 1.0


def build(query: str, hits, label: str = "This sample") -> TreeData | None:
    """Tree of the read and the best hit of up to MAX_SPECIES species; None with fewer than 2 usable hits."""
    from Bio.Align import PairwiseAligner
    from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

    best = {}
    for hit in hits:
        if hit.segment and hit.coverage >= 50 and hit.species not in best:
            best[hit.species] = hit
        if len(best) >= MAX_SPECIES:
            break
    if len(best) < 2:
        return None
    names = [label] + list(best)
    sequences = [query] + [h.segment for h in best.values()]
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score, aligner.mismatch_score = 2, -3
    aligner.open_gap_score, aligner.extend_gap_score = -5, -2
    if hasattr(type(aligner), "end_insertion_score"):
        aligner.end_insertion_score = aligner.end_deletion_score = 0
    else:
        aligner.target_end_gap_score = aligner.query_end_gap_score = 0
    n = len(names)
    matrix = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i):
            matrix[i][j] = matrix[j][i] = _distance(aligner, sequences[i], sequences[j])
    lower = [[matrix[i][j] for j in range(i + 1)] for i in range(n)]
    unique = [f"{k}|{name}" for k, name in enumerate(names)]  # Bio.Phylo needs distinct names
    tree = DistanceTreeConstructor().nj(DistanceMatrix(unique, lower))
    try:
        tree.root_at_midpoint()
    except Exception:
        pass
    for clade in tree.get_nonterminals():
        clade.name = None
    return TreeData(names, matrix, tree)


def figure(data: TreeData):
    """Plotly drawing of the tree: branch lengths in % difference, the sample highlighted."""
    import plotly.graph_objects as go

    tree = data.tree
    depths = tree.depths(unit_branch_lengths=False)
    leaves = tree.get_terminals()
    y = {leaf: i for i, leaf in enumerate(leaves)}

    def place(clade):
        if clade in y:
            return y[clade]
        positions = [place(child) for child in clade.clades]
        y[clade] = (min(positions) + max(positions)) / 2
        return y[clade]

    place(tree.root)
    xs, ys = [], []
    for clade in tree.find_clades():
        x0 = depths[clade] * 100
        if clade.clades:
            ys_children = [y[c] for c in clade.clades]
            xs += [x0, x0, None]
            ys += [min(ys_children), max(ys_children), None]
            for child in clade.clades:
                xs += [x0, depths[child] * 100, None]
                ys += [y[child], y[child], None]
    fig = go.Figure(go.Scatter(x=xs, y=ys, mode="lines", line=dict(color="#475569", width=1.5), hoverinfo="skip",
                               showlegend=False))
    names = [leaf.name.split("|", 1)[1] for leaf in leaves]
    sample = [leaf.name.startswith("0|") for leaf in leaves]
    fig.add_trace(go.Scatter(
        x=[depths[leaf] * 100 for leaf in leaves], y=[y[leaf] for leaf in leaves], mode="markers+text",
        text=[f"  <b>{n}</b>" if s else f"  <i>{n}</i>" for n, s in zip(names, sample)], textposition="middle right",
        marker=dict(size=[11 if s else 7 for s in sample], color=["#dc2626" if s else "#1d4ed8" for s in sample]),
        hovertext=[f"{n}: {depths[leaf] * 100:.2f}% from the root" for n, leaf in zip(names, leaves)],
        hoverinfo="text", showlegend=False,
    ))
    longest = max(depths.values()) * 100 or 1
    fig.update_xaxes(title="Difference (%)", range=[-longest * 0.02, longest * 1.9], showgrid=True, zeroline=False)
    fig.update_yaxes(visible=False, range=[-0.8, len(leaves) - 0.2])
    fig.update_layout(height=70 + 30 * len(leaves), margin=dict(l=10, r=10, t=10, b=40),
                      plot_bgcolor="rgba(0,0,0,0)", paper_bgcolor="rgba(0,0,0,0)")
    return fig


def closest_table(data: TreeData) -> list[dict]:
    """Difference of the sample from each candidate, closest first."""
    rows = [{"Organism": name, "Difference from the sample": f"{100 * data.matrix[0][k]:.2f}%"}
            for k, name in enumerate(data.names) if k]
    return sorted(rows, key=lambda r: float(r["Difference from the sample"].rstrip("%")))
