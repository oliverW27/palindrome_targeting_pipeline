#!/usr/bin/env python3
"""
Full-length maximum-likelihood tree for a transposase family, built with
IQ-TREE and coloured by Group A vs Group B. Replaces the mismatch-ratio +
UPGMA dendrogram from family_dendrogram.py for the sequence-based trees.
Modelled on IS630_workflow/1_sequence_alignment/align_and_cluster_IS630.py
(../tpase_3d_alignments/tpase_alignment_data/IS630_workflow).

Method
------
  - Input: an existing aligned FASTA (MAFFT --auto, from
    build_family_alignment.py, or the combined IS3+IS30 MSA that
    run_dendrograms.sh builds).
  - IQ-TREE: -st AA -m MFP (ModelFinder picks the substitution model)
    -B 1000 (ultrafast bootstrap) -seed 12345 -T 1, so reruns are
    reproducible.
  - IQ-TREE's tree is unrooted. For display only, it is rooted at the
    midpoint, or on --outgroup if given (falls back to midpoint with a
    warning if the outgroup isn't a clade). Topology is unaffected.
  - UFBoot support is shown on internal nodes (re-attached per split after
    re-rooting, so values stay on the right branches).

Groupings: groupings/{family}_groupings.txt, one Group-A element id per line
(same format as family_dendrogram.py / plddt_disorder.py). Everything else is
Group B.

IQ-TREE binary: $IQTREE_BIN if set, else the first of iqtree3/iqtree2/iqtree
on $PATH, else ~/anaconda3/envs/iqtree/bin/iqtree3.

Outputs
-------
  outputs/iqtree/{family}/{family}_ml.*               IQ-TREE files (.treefile,
                                                     .iqtree report incl. model)
  outputs/plddt_graphs/{family}/ml_tree_{family}_full_length.png   the figure

Usage
-----
    python family_ml_tree.py --family IS30 \\
        --alignment inputs/alignments/selected_IS30_tpases_aligned.fasta
    python family_ml_tree.py --family IS3 \\
        --alignment inputs/alignments/selected_IS3_tpases_aligned.fasta
"""

import argparse
import os
import shutil
import subprocess
import sys

from Bio import Phylo, SeqIO

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.collections import LineCollection
from matplotlib.transforms import offset_copy

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
GROUPINGS_DIR_DEFAULT = os.path.join(SCRIPT_DIR, "groupings")
OUT_DIR_DEFAULT = os.path.join(SCRIPT_DIR, "outputs", "plddt_graphs")
IQTREE_DIR_DEFAULT = os.path.join(SCRIPT_DIR, "outputs", "iqtree")

IQTREE_SEED = 12345
IQTREE_BOOTSTRAPS = 1000

# Group A blue, Group B red.
GROUP_COLORS = {"A": "#0072B2", "B": "#D62728"}


def short_name(seq_id):
    return seq_id.split("_transposase")[0].split("_tpase")[0]


def load_group_a(family, groupings_dir, groupings_file=None):
    """Return the lowercase Group-A element names for a family."""
    path = groupings_file or os.path.join(groupings_dir, f"{family}_groupings.txt")
    if not os.path.exists(path):
        sys.exit(f"Error: no groupings file at {path} for family {family}.")
    names = set()
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith("#"):
                names.add(line.lower())
    if not names:
        sys.exit(f"Error: no Group-A element ids in {path}.")
    return names


def find_iqtree():
    env = os.environ.get("IQTREE_BIN")
    if env:
        return env
    for name in ("iqtree3", "iqtree2", "iqtree"):
        path = shutil.which(name)
        if path:
            return path
    fallback = os.path.expanduser("~/anaconda3/envs/iqtree/bin/iqtree3")
    if os.path.exists(fallback):
        return fallback
    sys.exit("Error: IQ-TREE not found. Set IQTREE_BIN or put iqtree3 on $PATH.")


def run_iqtree(alignment, prefix):
    iqtree = find_iqtree()
    os.makedirs(os.path.dirname(prefix), exist_ok=True)
    cmd = [iqtree, "-s", alignment, "-st", "AA", "-m", "MFP",
           "-B", str(IQTREE_BOOTSTRAPS), "-seed", str(IQTREE_SEED),
           "-T", "1", "--prefix", prefix, "-redo", "-quiet"]
    print("Running IQ-TREE:", " ".join(cmd))
    subprocess.run(cmd, check=True)
    print(f"  Saved {prefix}.treefile (report: {prefix}.iqtree)")
    with open(prefix + ".iqtree") as f:
        for line in f:
            if line.startswith("Best-fit model according to"):
                print("  " + line.strip())
                break
    return prefix + ".treefile"


def root_tree(tree, outgroup):
    """Root for display; re-attach UFBoot support per split afterwards.

    UFBoot support belongs to a bipartition, but Newick stores it on a node.
    Re-rooting reverses the nodes on the path to the new root, which leaves
    those labels on the wrong branches. So record support per split first
    (keyed by the side not containing a fixed reference leaf) and reattach.
    """
    all_leaves = frozenset(l.name for l in tree.get_terminals())
    ref = min(all_leaves)

    def split_key(clade):
        side = frozenset(l.name for l in clade.get_terminals())
        return all_leaves - side if ref in side else side

    split_support = {split_key(c): c.confidence
                     for c in tree.get_nonterminals()
                     if c is not tree.root and c.confidence is not None}

    rooting = "midpoint"
    og = [n for n in outgroup if n in all_leaves]
    if og:
        og_set = frozenset(og)
        is_split = (og_set == all_leaves - og_set) or any(
            frozenset(l.name for l in c.get_terminals()) in (og_set, all_leaves - og_set)
            for c in tree.find_clades())
        if is_split:
            if len(og) == 1:
                leaf = next(l for l in tree.get_terminals() if l.name == og[0])
                tree.root_with_outgroup(leaf, outgroup_branch_length=(leaf.branch_length or 0) / 2)
            else:
                # Root on the complement's side if the outgroup itself spans the
                # current root (Bio.Phylo needs a clade it can find).
                target = tree.common_ancestor(og)
                if frozenset(l.name for l in target.get_terminals()) != og_set:
                    target = tree.common_ancestor(sorted(all_leaves - og_set))
                # Put the root halfway along the branch separating the two
                # sides (default would give the whole length to one side).
                tree.root_with_outgroup(
                    target, outgroup_branch_length=(target.branch_length or 0) / 2)
            rooting = f"outgroup ({', '.join(sorted(og))})"
        else:
            print(f"  WARNING: outgroup {sorted(og)} is not a clade in the ML tree; "
                  f"using midpoint rooting instead.")
    if rooting == "midpoint":
        tree.root_at_midpoint()

    tree.ladderize(reverse=True)
    for c in tree.get_nonterminals():
        c.confidence = None if c is tree.root else split_support.get(split_key(c))
    # With a bifurcating root, both root children carry the same split: show it once.
    if len(tree.root.clades) == 2:
        tree.root.clades[1].confidence = None
    return rooting


def node_positions(tree):
    """(x, y) of every clade, using the same layout rule as Bio.Phylo.draw."""
    xs = tree.depths()
    if not max(xs.values()):
        xs = tree.depths(unit_branch_lengths=True)
    n = tree.count_terminals()
    ys = {tip: n - i for i, tip in enumerate(reversed(tree.get_terminals()))}

    def calc(clade):
        for sub in clade:
            if sub not in ys:
                calc(sub)
        ys[clade] = (ys[clade.clades[0]] + ys[clade.clades[-1]]) / 2.0

    if tree.root.clades:
        calc(tree.root)
    return {c: (xs[c], ys[c]) for c in ys}


def place_support_labels(tree, fig, ax, fontsize=7, pad_px=1.5):
    """Draw UFBoot values next to their nodes without touching any branch.

    Every branch segment drawn by Phylo.draw, every existing text (leaf
    labels) and the legend are treated as obstacles. For each node, a few
    candidate spots around the node are tried in order, and the first one
    whose box (inflated by pad_px) hits nothing is used. Returns the number
    of labels that fitted nowhere (placed at the first candidate anyway).
    """
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    to_disp = ax.transData.transform

    # Branch segments in display coords: (x0, y0, x1, y1), axis-aligned.
    segments = []
    for coll in ax.collections:
        if isinstance(coll, LineCollection):
            for seg in coll.get_segments():
                (x0, y0), (x1, y1) = to_disp(seg[0]), to_disp(seg[-1])
                segments.append((min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1)))

    boxes = [t.get_window_extent(renderer) for t in ax.texts if t.get_text().strip()]
    legend = ax.get_legend()
    if legend is not None:
        boxes.append(legend.get_window_extent(renderer))
    ax_box = ax.get_window_extent(renderer)

    def clear(bb):
        x0, y0 = bb.x0 - pad_px, bb.y0 - pad_px
        x1, y1 = bb.x1 + pad_px, bb.y1 + pad_px
        if x0 < ax_box.x0 or x1 > ax_box.x1 or y0 < ax_box.y0 or y1 > ax_box.y1:
            return False
        for sx0, sy0, sx1, sy1 in segments:
            if sx0 <= x1 and sx1 >= x0 and sy0 <= y1 and sy1 >= y0:
                return False
        for b in boxes:
            if b.x0 <= x1 and b.x1 >= x0 and b.y0 <= y1 and b.y1 >= y0:
                return False
        return True

    pos = node_positions(tree)
    parent_of = {child: c for c in tree.find_clades() for child in c.clades}
    unplaced = 0
    for clade in tree.get_nonterminals():
        if clade is tree.root or clade.confidence is None:
            continue
        x, y = pos[clade]
        px = pos[parent_of[clade]][0] if clade in parent_of else 0
        label = f"{clade.confidence:.0f}"
        # (anchor x, anchor y, dx pt, dy pt, ha, va); y axis is inverted, so
        # va="bottom" with dy>0 sits visually above the branch.
        candidates = [
            (x, y, -2, 1.5, "right", "bottom"),          # above incoming branch, at node
            (x, y, -2, -1.5, "right", "top"),            # below incoming branch, at node
            ((x + px) / 2, y, 0, 1.5, "center", "bottom"),  # above branch midpoint
            ((x + px) / 2, y, 0, -1.5, "center", "top"),    # below branch midpoint
            (x, y, 3, 0, "left", "center"),               # just right of node
            (px, y, 2, 1.5, "left", "bottom"),            # above branch, at parent
            (px, y, 2, -1.5, "left", "top"),              # below branch, at parent
        ]
        placed = None
        for cx, cy, dx, dy, ha, va in candidates:
            t = ax.text(cx, cy, label, fontsize=fontsize, color="#444444", ha=ha, va=va,
                        transform=offset_copy(ax.transData, fig=fig, x=dx, y=dy,
                                              units="points"))
            bb = t.get_window_extent(renderer)
            if clear(bb):
                placed = t
                break
            t.remove()
        if placed is None:
            unplaced += 1
            cx, cy, dx, dy, ha, va = candidates[0]
            placed = ax.text(cx, cy, label, fontsize=fontsize, color="#444444", ha=ha, va=va,
                             transform=offset_copy(ax.transData, fig=fig, x=dx, y=dy,
                                                   units="points"))
        boxes.append(placed.get_window_extent(renderer))
    return unplaced


def plot_tree(treefile, family, group_a, out_png, outgroup):
    tree = Phylo.read(treefile, "newick")
    for leaf in tree.get_terminals():
        leaf.name = short_name(leaf.name)
    rooting = root_tree(tree, outgroup)

    def color_for(name):
        name = name.strip()
        return GROUP_COLORS["A" if name.lower() in group_a else "B"]

    leaf_names = {l.name for l in tree.get_terminals()}
    n_leaves = len(leaf_names)
    fig, ax = plt.subplots(figsize=(9, max(5, n_leaves * 0.4)))

    Phylo.draw(
        tree, axes=ax, do_show=False,
        label_func=lambda c: c.name if c.is_terminal() else None,
        label_colors=color_for,
        branch_labels=lambda c: None,  # Phylo would draw confidences by default
    )
    for txt in ax.texts:
        name = txt.get_text().strip()
        if name in leaf_names:
            txt.set_fontweight("bold")
            txt.set_fontsize(10)
        elif name:
            txt.set_fontsize(7)
            txt.set_color("#444444")

    legend = [mpatches.Patch(facecolor=GROUP_COLORS["A"], label="Group A"),
              mpatches.Patch(facecolor=GROUP_COLORS["B"], label="Group B")]
    ax.legend(handles=legend, loc="upper left", fontsize=8)

    ax.set_xlabel("Substitutions per site")
    ax.set_ylabel("")
    ax.set_yticks([])
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.set_title(f"{family}: IQ-TREE ML tree (UFBoot support on nodes; "
                 f"rooted by {rooting} for display)", fontsize=9)

    plt.tight_layout()
    n_moved = place_support_labels(tree, fig, ax)
    if n_moved:
        print(f"  WARNING: {n_moved} support label(s) could not be placed clear of "
              f"all branches; check the figure.")
    plt.savefig(out_png, dpi=150)
    plt.close()
    print(f"  -> Saved: {out_png}")


def main():
    parser = argparse.ArgumentParser(
        description="Full-length IQ-TREE ML tree, coloured by Group A/B",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument("--alignment", required=True, help="Aligned protein FASTA")
    parser.add_argument("--family", required=True,
                        help="Family label for groupings lookup and output names (e.g. IS30)")
    parser.add_argument("--outgroup", nargs="+", default=None,
                        help="Element name(s) to root on for display (default: midpoint)")
    parser.add_argument("--out-dir", default=OUT_DIR_DEFAULT,
                        help="Base directory for the PNG; a {family} subfolder is created")
    parser.add_argument("--iqtree-dir", default=IQTREE_DIR_DEFAULT,
                        help="Base directory for IQ-TREE outputs; a {family} subfolder is created")
    parser.add_argument("--groupings", default=None,
                        help="Path to a groupings file; overrides --groupings-dir lookup")
    parser.add_argument("--groupings-dir", default=GROUPINGS_DIR_DEFAULT)
    args = parser.parse_args()

    records = list(SeqIO.parse(args.alignment, "fasta"))
    if len(records) < 4:
        sys.exit(f"Error: IQ-TREE needs at least 4 sequences; {args.alignment} has {len(records)}")
    print(f"{args.family}: {len(records)} sequences from {args.alignment}")

    group_a = load_group_a(args.family, args.groupings_dir, args.groupings)

    prefix = os.path.join(args.iqtree_dir, args.family, f"{args.family}_ml")
    treefile = run_iqtree(args.alignment, prefix)

    out_dir = os.path.join(args.out_dir, args.family)
    os.makedirs(out_dir, exist_ok=True)
    out_png = os.path.join(out_dir, f"ml_tree_{args.family}_full_length.png")
    plot_tree(treefile, args.family, group_a, out_png,
              args.outgroup or [])


if __name__ == "__main__":
    main()
