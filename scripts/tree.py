"""IQ-TREE ML tree of the IS3 transposases, rooted on the IS30 outgroup, coloured PT/NPT."""
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
from Bio import Phylo
from matplotlib.collections import LineCollection
from matplotlib.transforms import offset_copy

from common import OUTPUTS, TREE_ALIGNMENT, groups

OUTGROUP = "IS30"
OUT_DIR = OUTPUTS / "tree"
PREFIX = OUT_DIR / "IS3_IS30"
COLORS = {"PT": "#0072B2", "NPT": "#D62728", "outgroup": "#6b6b6b"}


def run_iqtree():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    subprocess.run(["iqtree3", "-s", TREE_ALIGNMENT, "-st", "AA", "-m", "MFP",
                    "-B", "1000", "-seed", "12345", "-T", "1",
                    "--prefix", PREFIX, "-redo", "-quiet"], check=True)
    model = next(l for l in open(f"{PREFIX}.iqtree") if l.startswith("Best-fit model"))
    print(model.strip())
    return f"{PREFIX}.treefile"


def root_on_outgroup(tree):
    """Root on the outgroup, keeping each UFBoot value on its own bipartition."""
    leaves = frozenset(l.name for l in tree.get_terminals())
    ref = min(leaves)

    def split(clade):
        side = frozenset(l.name for l in clade.get_terminals())
        return leaves - side if ref in side else side

    support = {split(c): c.confidence for c in tree.get_nonterminals()
               if c is not tree.root and c.confidence is not None}
    leaf = next(l for l in tree.get_terminals() if l.name == OUTGROUP)
    tree.root_with_outgroup(leaf, outgroup_branch_length=(leaf.branch_length or 0) / 2)
    tree.ladderize(reverse=True)
    for c in tree.get_nonterminals():
        c.confidence = None if c is tree.root else support.get(split(c))
    a, b = tree.root.clades
    for c in (a, b):
        if not c.is_terminal():
            c.confidence = a.confidence if a.confidence is not None else b.confidence


def node_positions(tree):
    xs = tree.depths()
    n = tree.count_terminals()
    ys = {tip: n - i for i, tip in enumerate(reversed(tree.get_terminals()))}

    def calc(clade):
        for sub in clade:
            if sub not in ys:
                calc(sub)
        ys[clade] = (ys[clade.clades[0]] + ys[clade.clades[-1]]) / 2

    calc(tree.root)
    return {c: (xs[c], ys[c]) for c in ys}


def place_support_labels(tree, fig, ax, pad=1.5):
    """Put each UFBoot value at the first nearby spot that overlaps no branch or label."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    segments = []
    for coll in ax.collections:
        if isinstance(coll, LineCollection):
            for seg in coll.get_segments():
                (x0, y0), (x1, y1) = ax.transData.transform(seg[0]), ax.transData.transform(seg[-1])
                segments.append((min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1)))
    boxes = [t.get_window_extent(renderer) for t in ax.texts if t.get_text().strip()]
    boxes.append(ax.get_legend().get_window_extent(renderer))
    frame = ax.get_window_extent(renderer)

    def clear(bb):
        x0, y0, x1, y1 = bb.x0 - pad, bb.y0 - pad, bb.x1 + pad, bb.y1 + pad
        if x0 < frame.x0 or x1 > frame.x1 or y0 < frame.y0 or y1 > frame.y1:
            return False
        obstacles = segments + [(b.x0, b.y0, b.x1, b.y1) for b in boxes]
        return not any(a0 <= x1 and a1 >= x0 and b0 <= y1 and b1 >= y0
                       for a0, b0, a1, b1 in obstacles)

    def text(spot, label):
        x, y, dx, dy, ha, va = spot
        return ax.text(x, y, label, fontsize=7, color="#444444", ha=ha, va=va,
                       transform=offset_copy(ax.transData, fig=fig, x=dx, y=dy, units="points"))

    pos = node_positions(tree)
    parent = {child: c for c in tree.find_clades() for child in c.clades}
    for clade in tree.get_nonterminals():
        if clade is tree.root or clade.confidence is None:
            continue
        x, y = pos[clade]
        px = pos[parent[clade]][0]
        spots = [(x, y, -2, 1.5, "right", "bottom"), (x, y, -2, -1.5, "right", "top"),
                 ((x + px) / 2, y, 0, 1.5, "center", "bottom"),
                 ((x + px) / 2, y, 0, -1.5, "center", "top"),
                 (x, y, 3, 0, "left", "center"),
                 (px, y, 2, 1.5, "left", "bottom"), (px, y, 2, -1.5, "left", "top")]
        label = f"{clade.confidence:.0f}"
        for spot in spots:
            t = text(spot, label)
            if clear(t.get_window_extent(renderer)):
                break
            t.remove()
        else:
            print(f"warning: support label {label} overlaps the drawing")
            t = text(spots[0], label)
        boxes.append(t.get_window_extent(renderer))


def plot(treefile):
    tree = Phylo.read(treefile, "newick")
    root_on_outgroup(tree)
    group = {**groups(), OUTGROUP: "outgroup"}
    leaves = {l.name for l in tree.get_terminals()}

    fig, ax = plt.subplots(figsize=(9, max(5, len(leaves) * 0.4)))
    Phylo.draw(tree, axes=ax, do_show=False,
               label_func=lambda c: c.name if c.is_terminal() else None,
               label_colors=lambda name: COLORS[group[name.strip()]],
               branch_labels=lambda c: None)
    for t in ax.texts:
        if t.get_text().strip() in leaves:
            t.set_fontweight("bold")
            t.set_fontsize(10)
    ax.legend(handles=[mpatches.Patch(facecolor=COLORS[g], label=g.capitalize() if g == "outgroup" else g)
                       for g in COLORS], loc="upper left", fontsize=8)
    ax.set_xlabel("Substitutions per site")
    ax.set_ylabel("")
    ax.set_yticks([])
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.set_title(f"IS3: IQ-TREE ML tree (UFBoot support on nodes; rooted on {OUTGROUP})", fontsize=9)
    plt.tight_layout()
    place_support_labels(tree, fig, ax)
    out = OUT_DIR / "IS3_IS30_tree.png"
    plt.savefig(out, dpi=150)
    print(f"wrote {out}")


plot(run_iqtree())
