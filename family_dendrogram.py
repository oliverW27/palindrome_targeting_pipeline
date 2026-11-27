#!/usr/bin/env python3
"""
Full-length sequence-similarity dendrogram for an entire alignment, coloured by
Group A vs Group B. Decoupled from plddt_disorder.py: no pLDDT/AlphaFold data
needed, just the alignment FASTA. Same distance/clustering method as the local
dendrograms that script generates for significant pLDDT blocks, but run over
the whole aligned sequence length instead of a padded significant region.

Groupings file (--groupings FILE, or --groupings-dir, default "groupings/" next to this script), required:
    Plain text at "{groupings-dir}/{family}_groupings.txt". One Group-A element id
    per line (bare id, matched case-insensitively against alignment IDs after
    stripping "_transposase"/"_tpase"). Every other element in the alignment is
    assigned to Group B. Lines starting with "#" are ignored. If no such file
    exists for --family, the script exits with an error.

Usage
-----
    python family_dendrogram.py \\
        --family IS30 \\
        --alignment inputs/alignments/selected_IS30_tpases_aligned.fasta
"""

from Bio import SeqIO
from scipy.spatial.distance import squareform
from scipy.cluster.hierarchy import linkage, dendrogram

import matplotlib.pyplot as plt
import argparse
import os
import sys

GROUPINGS_DIR_DEFAULT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "groupings")
OUT_DIR_DEFAULT = "outputs/plddt_graphs"


def get_group(seq_id, group_a_prefixes):
    """Assign group A or B based on manual prefixes (same rule as plddt_disorder.py)."""
    name = seq_id.lower().replace("transposase", "tpase")
    prefix = f"fold_{name}"
    parts = prefix.split('_')
    if len(parts) > 1:
        for p in group_a_prefixes:
            if len(p.split('_')) > 1 and p.split('_')[1] == parts[1]:
                return "A"
    return "B"


def load_group_a_prefixes(family, groupings_dir, groupings_file=None):
    """Load Group-A element ids from groupings/{family}_groupings.txt (see module docstring)."""
    filepath = groupings_file or os.path.join(groupings_dir, f"{family}_groupings.txt")
    if not os.path.exists(filepath):
        sys.exit(f"Error: no groupings file at {filepath} for family {family}.")

    prefixes = set()
    with open(filepath) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            prefixes.add(f"fold_{line.lower()}")

    if not prefixes:
        sys.exit(f"Error: {filepath} exists but contains no element ids.")

    return prefixes


def plot_family_dendrogram(records, family, out_dir, group_a_prefixes):
    """Cluster full-length aligned sequences by similarity and save a dendrogram."""
    seqs = [str(rec.seq) for rec in records]
    labels = [f"{rec.id} ({get_group(rec.id, group_a_prefixes)})" for rec in records]

    n_seqs = len(seqs)
    dist_matrix = [[0.0] * n_seqs for _ in range(n_seqs)]
    for i in range(n_seqs):
        for j in range(i + 1, n_seqs):
            mismatches = 0
            valid_cols = 0
            for c1, c2 in zip(seqs[i], seqs[j]):
                if c1 == "-" and c2 == "-":
                    continue
                valid_cols += 1
                if c1 != c2:
                    mismatches += 1
            dist = mismatches / valid_cols if valid_cols > 0 else 0
            dist_matrix[i][j] = dist
            dist_matrix[j][i] = dist

    condensed_dist = squareform(dist_matrix, checks=False)
    Z = linkage(condensed_dist, method='average')

    fig, ax = plt.subplots(figsize=(8, max(5, n_seqs * 0.25)))
    dendrogram(Z, labels=labels, orientation='left', ax=ax,
               leaf_font_size=9,   color_threshold=0)
    ax.invert_xaxis()
    # Colour y-axis labels by group
    for lbl in ax.get_ymajorticklabels():
        text = lbl.get_text()
        lbl.set_color("tab:blue" if "(A)" in text else "tab:red")
        if "IS1397" in text or "ISKpn1" in text:
            lbl.set_color("tab:green")
        if "ISEnfa3" in text:
            lbl.set_color("tab:orange")
    # Clustering runs on distance (mismatch ratio), but display as similarity %
    # (100 x (1 - mismatch ratio)): higher/further-right = more similar.
    ax.xaxis.set_major_formatter(lambda x, pos: f"{100 * (1 - x):.0f}")
    ax.set_xlim(ax.get_xlim()[::-1])

    ax.set_title(f"Full-Length Sequence Similarity ({family})")
    ax.set_xlabel("Sequence Similarity (%)")

    plt.tight_layout()
    filename = os.path.join(out_dir, f"dendrogram_{family}_full_length.png")
    plt.savefig(filename, dpi=150)
    plt.close()
    print(f"  -> Saved: {filename}")


def main():
    parser = argparse.ArgumentParser(
        description="Full-length sequence-similarity dendrogram, coloured by Group A/B",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument("--alignment", required=True,
                        help="Path to aligned FASTA (e.g. inputs/alignments/selected_IS30_tpases_aligned.fasta)")
    parser.add_argument("--family", required=True,
                        help="Short family label used in output filename/title (e.g. IS30)")
    parser.add_argument("--out-dir", default=OUT_DIR_DEFAULT,
                        help=f"Base directory to save PNG output into; a {{family}} subfolder is created "
                             f"under it (default: {OUT_DIR_DEFAULT})")
    parser.add_argument("--groupings", default=None,
                        help="Path to a groupings file; overrides --groupings-dir lookup")
    parser.add_argument("--groupings-dir", default=GROUPINGS_DIR_DEFAULT,
                        help="Directory containing {family}_groupings.txt files, one Group-A element id "
                             f"per line (default: groupings/ next to this script)")
    args = parser.parse_args()

    out_dir = os.path.join(args.out_dir, args.family)
    os.makedirs(out_dir, exist_ok=True)

    group_a_prefixes = load_group_a_prefixes(args.family, args.groupings_dir, args.groupings)

    records = list(SeqIO.parse(args.alignment, "fasta"))
    if not records:
        sys.exit(f"Error: no sequences found in {args.alignment}")

    plot_family_dendrogram(records, args.family, out_dir, group_a_prefixes)


if __name__ == "__main__":
    main()
