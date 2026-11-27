#!/usr/bin/env python3
"""
Full-length STRUCTURAL similarity dendrogram for an entire family, coloured by
Group A vs Group B. Same look/output convention as family_dendrogram.py (which
clusters by sequence identity), but the pairwise distance here comes from
TM-align structural alignment of AlphaFold models instead of the alignment
FASTA. Restricted to families with a TMalign-compatible structure set on disk;
currently only IS3 and IS30 are supported (see FAMILY_ALIGNMENTS below), plus
the combined IS3_IS30 pseudo-family (COMBINED_FAMILIES) which just pools both
families' elements -- structural comparison needs no shared MSA, since
TM-align aligns each pair itself.

Requires:
    - The TMalign binary (--tmalign, default: bin/TMalign next to this script)
    - AlphaFold model folders (--af-dir, default ~/Downloads), same
      "fold_{element_id}_monomer" layout plddt_disorder.py uses. The
      highest-pTM model's CIF file is used as each element's structure.

Groupings file (--groupings FILE, or --groupings-dir, default "groupings/" next to this script): same format/lookup as
plddt_disorder.py and family_dendrogram.py. For --family IS3_IS30, this looks
up groupings/IS3_IS30_groupings.txt (the union of the two families' Group-A
element ids).

Usage
-----
    python family_dendrogram_structural.py --family IS30
    python family_dendrogram_structural.py --family IS3
    python family_dendrogram_structural.py --family IS3_IS30
"""

from Bio import SeqIO
from scipy.spatial.distance import squareform
from scipy.cluster.hierarchy import linkage, dendrogram

import matplotlib.pyplot as plt
import argparse
import glob
import json
import os
import re
import subprocess
import sys

GROUPINGS_DIR_DEFAULT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "groupings")
OUT_DIR_DEFAULT = "outputs/plddt_graphs"
AF_BASE_DEFAULT = os.path.expanduser("~/Downloads")
TMALIGN_DEFAULT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "bin", "TMalign")

# Alignment FASTA per supported family, used only to enumerate which element
# IDs belong to the family (sequences themselves aren't used for anything
# structural). Only families with a usable structure set are wired up here.
FAMILY_ALIGNMENTS = {
    "IS3": "inputs/alignments/selected_IS3_tpases_aligned.fasta",
    "IS30": "inputs/alignments/selected_IS30_tpases_aligned.fasta",
}

# Combined pseudo-family: union of IS3 and IS30 elements. Structural
# comparison doesn't need a shared MSA (TM-align aligns each pair itself), so
# this just pools both families' element lists; hardcoded since no more
# families are expected.
COMBINED_FAMILIES = {
    "IS3_IS30": ["IS3", "IS30"],
}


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


def find_af_folder(seq_id, af_base):
    """Derive AlphaFold folder path from sequence ID (same rule as plddt_disorder.py)."""
    name = seq_id.lower().replace("transposase", "tpase")
    folder = os.path.join(af_base, f"fold_{name}_monomer")
    if os.path.isdir(folder):
        return folder
    return None


def pick_best_model_cif(folder):
    """Pick the CIF file for the model with highest pTM (same rule as plddt_disorder.py)."""
    cif_indices = set()
    for path in glob.glob(os.path.join(folder, "*_model_*.cif")):
        idx = int(path.rsplit("_", 1)[-1].replace(".cif", ""))
        cif_indices.add(idx)

    if not cif_indices:
        return None

    best_idx = None
    best_ptm = -1
    for path in sorted(glob.glob(os.path.join(folder, "*_summary_confidences_*.json"))):
        idx = int(path.rsplit("_", 1)[-1].replace(".json", ""))
        if idx not in cif_indices:
            continue
        with open(path) as f:
            data = json.load(f)
        ptm = data.get("ptm", 0)
        if ptm > best_ptm:
            best_ptm = ptm
            best_idx = idx

    if best_idx is None:
        return None
    matches = glob.glob(os.path.join(folder, f"*_model_{best_idx}.cif"))
    return matches[0] if matches else None


TM_SCORE_RE = re.compile(
    r"TM-score=\s*([\d.]+)\s*\(if normalized by length of Chain_(\d)")


def run_tmalign(cif1, cif2, tmalign_bin):
    """Run TM-align on a pair of structures; return the average of the two
    length-normalised TM-scores (symmetric similarity in [0, 1])."""
    result = subprocess.run(
        [tmalign_bin, cif1, cif2],
        capture_output=True, text=True)
    if result.returncode != 0:
        sys.exit(f"Error: TMalign failed on {cif1} vs {cif2}:\n{result.stderr}")

    scores = {chain: float(score) for score, chain in TM_SCORE_RE.findall(result.stdout)}
    if "1" not in scores or "2" not in scores:
        sys.exit(f"Error: could not parse TM-scores from TMalign output for "
                  f"{cif1} vs {cif2}")

    return (scores["1"] + scores["2"]) / 2


def plot_structural_dendrogram(seq_ids, cif_paths, family, out_dir, group_a_prefixes, tmalign_bin):
    """Run pairwise TM-align, cluster by structural similarity, and save a dendrogram."""
    labels = [f"{sid} ({get_group(sid, group_a_prefixes)})" for sid in seq_ids]

    n = len(seq_ids)
    dist_matrix = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            print(f"  TM-align: {seq_ids[i]} vs {seq_ids[j]}")
            tm_score = run_tmalign(cif_paths[i], cif_paths[j], tmalign_bin)
            dist = 1 - tm_score
            dist_matrix[i][j] = dist
            dist_matrix[j][i] = dist

    condensed_dist = squareform(dist_matrix, checks=False)
    Z = linkage(condensed_dist, method='average')

    fig, ax = plt.subplots(figsize=(8, max(5, n * 0.25)))
    dendrogram(Z, labels=labels, orientation='right', ax=ax,
               leaf_font_size=9, color_threshold=0)

    # Colour y-axis labels by group
    for lbl in ax.get_ymajorticklabels():
        text = lbl.get_text()
        lbl.set_color("tab:blue" if "(A)" in text else "tab:red")

    # Clustering runs on distance (1 - TM-score), but display as similarity %
    # (100 x TM-score): higher/further-right = more similar.
    ax.xaxis.set_major_formatter(lambda x, pos: f"{100 * (1 - x):.0f}")
    ax.set_xlim(ax.get_xlim()[::-1])

    ax.set_title(f"Full-Length Structural Similarity ({family})")
    ax.set_xlabel("TM-score Similarity (%)")

    plt.tight_layout()
    filename = os.path.join(out_dir, f"dendrogram_{family}_full_length_structural.png")
    plt.savefig(filename, dpi=150)
    plt.close()
    print(f"  -> Saved: {filename}")


def main():
    parser = argparse.ArgumentParser(
        description="Full-length structural (TM-align) similarity dendrogram, coloured by Group A/B",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument("--family", required=True,
                        choices=sorted(list(FAMILY_ALIGNMENTS) + list(COMBINED_FAMILIES)),
                        help="Family to run (IS3, IS30, or the combined IS3_IS30)")
    parser.add_argument("--af-dir", default=AF_BASE_DEFAULT,
                        help=f"Directory containing fold_<element>_monomer AlphaFold output folders "
                             f"(default: {AF_BASE_DEFAULT})")
    parser.add_argument("--tmalign", default=TMALIGN_DEFAULT,
                        help=f"Path to the TMalign binary (default: {TMALIGN_DEFAULT})")
    parser.add_argument("--out-dir", default=OUT_DIR_DEFAULT,
                        help=f"Base directory to save PNG output into; a {{family}} subfolder is created "
                             f"under it (default: {OUT_DIR_DEFAULT})")
    parser.add_argument("--groupings", default=None,
                        help="Path to a groupings file; overrides --groupings-dir lookup")
    parser.add_argument("--groupings-dir", default=GROUPINGS_DIR_DEFAULT,
                        help="Directory containing {family}_groupings.txt files, one Group-A element id "
                             f"per line (default: groupings/ next to this script)")
    args = parser.parse_args()

    if not os.path.isfile(args.tmalign) or not os.access(args.tmalign, os.X_OK):
        sys.exit(f"Error: TMalign binary not found or not executable at {args.tmalign}")

    out_dir = os.path.join(args.out_dir, args.family)
    os.makedirs(out_dir, exist_ok=True)

    group_a_prefixes = load_group_a_prefixes(args.family, args.groupings_dir, args.groupings)

    sub_families = COMBINED_FAMILIES.get(args.family, [args.family])
    records = []
    for fam in sub_families:
        fam_records = list(SeqIO.parse(FAMILY_ALIGNMENTS[fam], "fasta"))
        if not fam_records:
            sys.exit(f"Error: no sequences found in {FAMILY_ALIGNMENTS[fam]}")
        records.extend(fam_records)

    seq_ids = []
    cif_paths = []
    for rec in records:
        folder = find_af_folder(rec.id, args.af_dir)
        if folder is None:
            print(f"  {rec.id}: no AlphaFold folder found, skipping")
            continue
        cif = pick_best_model_cif(folder)
        if cif is None:
            print(f"  {rec.id}: no usable CIF model found, skipping")
            continue
        seq_ids.append(rec.id)
        cif_paths.append(cif)

    if len(seq_ids) < 2:
        sys.exit(f"Error: fewer than 2 elements with structures found for {args.family}")

    plot_structural_dendrogram(seq_ids, cif_paths, args.family, out_dir,
                                group_a_prefixes, args.tmalign)


if __name__ == "__main__":
    main()
