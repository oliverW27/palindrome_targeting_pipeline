#!/usr/bin/env python3
"""
Map reference coordinates to aligned sequences, compare pLDDT, and test group differences.
Generates local dendrograms for regions with significant pLDDT differences.

Input formats
-------------
Alignment FASTA (--alignment):
    Standard aligned FASTA. Headers are of the form ">{ELEMENT_ID}_transposase length={N}aa"
    (the "_transposase"/"_tpase" suffix and length annotation are optional/stripped
    automatically). One header, --reference, must exactly match the sequence to number
    positions against.

Enrichment file (--enrichment), optional:
    Plain text, tab-separated: "{element_id}<TAB>{value}", one element per line.
    Lines starting with "#" are ignored. element_id is matched case-insensitively
    against the alignment IDs (after stripping "_transposase"/"_tpase").

AlphaFold model folders (--af-dir):
    A directory (default ~/Downloads) containing one subfolder per element named
    "fold_{element_id_lowercase}_monomer" (with "transposase" replaced by "tpase"),
    each holding AlphaFold3 "*_model_N.cif" and "*_summary_confidences_N.json" files.
    This is the one external, non-project data dependency.

Groupings file (--groupings FILE, or --groupings-dir, default "groupings/" next to this script), required:
    Plain text at "{groupings-dir}/{family}_groupings.txt". One Group-A element id
    per line (bare id, matched case-insensitively the same way --enrichment ids
    are matched). Every other element in the alignment is assigned to Group B.
    Lines starting with "#" are ignored. If no such file exists for --family, the
    script exits with an error.

Running for a different family
-------------------------------
    python plddt_disorder.py \\
        --family IS630 \\
        --alignment inputs/alignments/selected_IS630_tpases_aligned.fasta \\
        --reference IS630_transposase \\
        --enrichment inputs/enrichment/IS630_enrichment.txt \\
        --region 125 175

--family is used to label output filenames/titles, to look up
groupings/{family}_groupings.txt, and as the subfolder under --out-dir that
plots are saved into; it does not need to match anything inside the FASTA.
--enrichment may be omitted entirely (correlation and --color-by-enrichment
are then unavailable). Multiple --region ranges may be given.
"""

from Bio import SeqIO
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy import stats
from statsmodels.stats.multitest import multipletests
from scipy.spatial.distance import squareform
from scipy.cluster.hierarchy import linkage, dendrogram

import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import matplotlib.cm as cm
from matplotlib.patches import Patch
import numpy as np
import argparse
import json
import glob
import os
import sys

# --- Defaults (all overridable via CLI) ---
SIG_THRESHOLD = 0.05
AF_BASE_DEFAULT = os.path.expanduser("~/Downloads")
GROUPINGS_DIR_DEFAULT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "groupings")


# Reference positions to calculate the pLDDT difference (POS1 - POS2)
DIFF_POS1 = 380
DIFF_POS2 = 395

# Disorder = 1 - pLDDT/100; a per-residue pLDDT below this is treated as "disordered"
DISORDER_THRESHOLD = 0.5
PLDDT_ORDER_CUTOFF = (1 - DISORDER_THRESHOLD) * 100  # 50

# Perceptually distinct colours for per-element mode (up to 14)
DISTINCT_COLORS = [
    "#e6194b", "#3cb44b", "#4363d8", "#f58231", "#911eb4",
    "#42d4f4", "#f032e6", "#bfef45", "#fabed4", "#469990",
    "#dcbeff", "#9A6324", "#800000", "#000075",
]


def get_group(seq_id, group_a_prefixes):
    """Assign group A or B based on manual prefixes."""
    name = seq_id.lower().replace("transposase", "tpase")
    prefix = f"fold_{name}"
    parts = prefix.split('_')
    if len(parts) > 1:
        for p in group_a_prefixes:
            if len(p.split('_')) > 1 and p.split('_')[1] == parts[1]:
                return "A"
    return "B"


def load_group_a_prefixes(family, groupings_dir, groupings_file=None):
    """Load Group-A element ids from groupings/{family}_groupings.txt.

    Each non-comment line is a bare element id (matched the same way
    --enrichment ids are matched). Returns a set of "fold_{id}" prefixes,
    the form get_group() compares against. Exits with an error if no
    groupings file exists for family.
    """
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


def seq_id_to_element_name(seq_id):
    """Strip common suffixes to get the bare element name for enrichment matching."""
    name = seq_id.lower()
    for suffix in ("_transposase", "_tpase"):
        if name.endswith(suffix):
            name = name[: -len(suffix)]
    return name


def load_raw_enrichments(filepath, seq_ids):
    """Read the enrichment file and return a dictionary of bare seq_id -> raw enrichment values."""
    raw = {}
    if not filepath or not os.path.exists(filepath):
        return raw

    with open(filepath) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 2:
                continue
            raw[parts[0].lower()] = float(parts[1])

    matched = {}
    for sid in seq_ids:
        key = seq_id_to_element_name(sid)
        if key in raw:
            matched[sid] = raw[key]

    return matched


def load_enrichment_colors(filepath, seq_ids):
    """Build seq_id -> RGBA color map using a blue-to-red gradient based on enrichment rank."""
    matched = load_raw_enrichments(filepath, seq_ids)

    if not matched:
        sys.exit(f"Error: no enrichment values matched any sequence IDs.")

    # Extract keys and values to calculate ranks
    sids = list(matched.keys())
    vals = list(matched.values())

    # Calculate ranks (handles ties automatically by averaging the ranks)
    ranks = stats.rankdata(vals)

    # Normalise based on rank min/max and map through coolwarm (blue → red)
    vmin, vmax = min(ranks), max(ranks)
    norm = mcolors.Normalize(vmin=vmin, vmax=vmax)
    cmap = cm.coolwarm

    colors = {}
    for sid, rank in zip(sids, ranks):
        colors[sid] = cmap(norm(rank))

    return colors, norm, cmap


def ungapped_to_alignment(ref_seq, start, end):
    """Map 1-based ungapped coords to alignment column indices."""
    pos = 0
    aln_start = None
    aln_end = None
    for i, char in enumerate(ref_seq):
        if char not in ("-", "."):
            pos += 1
            if pos == start:
                aln_start = i
            if pos == end:
                aln_end = i + 1
                break
    if aln_start is None or aln_end is None:
        sys.exit(f"Error: coords ({start}, {end}) out of range (max ungapped pos: {pos})")
    return aln_start, aln_end


def alignment_to_ungapped_map(seq, aln_start, aln_end):
    """Return list of (ungapped_pos or None) for each alignment column."""
    offset = sum(1 for c in seq[:aln_start] if c not in ("-", "."))
    positions = []
    pos = offset
    for c in seq[aln_start:aln_end]:
        if c not in ("-", "."):
            pos += 1
            positions.append(pos)
        else:
            positions.append(None)
    return positions


def column_plddt(seq_positions, plddt, avg_gaps=False):
    """Return pLDDT per alignment column (np.nan where unavailable).

    Gap columns are np.nan unless avg_gaps is set, in which case they take the
    mean pLDDT of the last residue before and the next residue after the gap.
    Terminal gaps (no residue on one side) stay np.nan.
    """
    vals = [plddt[sp - 1] if sp is not None and sp <= len(plddt) else np.nan
            for sp in seq_positions]
    if not avg_gaps:
        return vals
    # Ungapped position of the residue preceding each gap column; positions are
    # contiguous, so the following residue is always prev + 1.
    prev = None
    for i, sp in enumerate(seq_positions):
        if sp is not None:
            prev = sp
            continue
        if prev is None:
            nxt = next((p for p in seq_positions[i:] if p is not None), None)
            prev = nxt - 1 if nxt is not None else None
        if prev is not None and 1 <= prev and prev + 1 <= len(plddt):
            vals[i] = (plddt[prev - 1] + plddt[prev]) / 2
    return vals


def find_af_folder(seq_id, af_base):
    """Derive AlphaFold folder path from sequence ID."""
    name = seq_id.lower().replace("transposase", "tpase")
    folder = os.path.join(af_base, f"fold_{name}_monomer")
    if os.path.isdir(folder):
        return folder
    return None


def pick_best_model(folder):
    """Pick model with highest pTM, only considering models with a CIF file."""
    cif_indices = set()
    for path in glob.glob(os.path.join(folder, "*_model_*.cif")):
        idx = int(path.rsplit("_", 1)[-1].replace(".cif", ""))
        cif_indices.add(idx)

    if not cif_indices:
        return None, None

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
    return best_idx, best_ptm


def get_plddt(folder, model_idx):
    """Extract per-residue pLDDT from CIF B-factor column (CA atoms, protein chain only)."""
    matches = glob.glob(os.path.join(folder, f"*_model_{model_idx}.cif"))
    if not matches:
        sys.exit(f"No CIF file for model {model_idx} in {folder}")

    cif = MMCIF2Dict(matches[0])
    atom_names = cif["_atom_site.label_atom_id"]
    bfactors = cif["_atom_site.B_iso_or_equiv"]
    chain_ids = cif["_atom_site.label_asym_id"]
    comp_ids = cif["_atom_site.label_comp_id"]

    aa3 = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
           "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"}

    plddt = []
    for atom, bf, chain, comp in zip(atom_names, bfactors, chain_ids, comp_ids):
        if atom == "CA" and comp in aa3:
            plddt.append(float(bf))

    if not plddt:
        sys.exit(f"No CA atoms found in {matches[0]}")
    return plddt


def compute_group_stats(group_traces_a, group_traces_b, alpha=SIG_THRESHOLD):
    """Per-position Mann-Whitney U test with FDR correction."""
    arr_a = np.array(group_traces_a)
    arr_b = np.array(group_traces_b)
    n_pos = arr_a.shape[1]
    pvals = np.full(n_pos, np.nan)
    effect_sizes = np.full(n_pos, np.nan)

    for i in range(n_pos):
        vals_a = arr_a[:, i][~np.isnan(arr_a[:, i])]
        vals_b = arr_b[:, i][~np.isnan(arr_b[:, i])]
        if len(vals_a) >= 3 and len(vals_b) >= 3:
            _, p = stats.mannwhitneyu(vals_a, vals_b, alternative="two-sided")
            pvals[i] = p
            effect_sizes[i] = np.mean(vals_b) - np.mean(vals_a)

    valid_mask = ~np.isnan(pvals)
    fdr = np.full(n_pos, np.nan)
    if np.any(valid_mask):
        _, fdr_vals, _, _ = multipletests(pvals[valid_mask], alpha=alpha, method="fdr_bh")
        fdr[valid_mask] = fdr_vals

    return fdr, effect_sizes


def plot_local_dendrogram(records, aln_start, aln_end, block_aln_start, block_aln_end,
                          start_pos, end_pos, family, out_dir, group_a_prefixes,
                          color_by_element=False, element_colors=None, enrichment_colors=None):
    """Generate and save a mini dendrogram for a specific alignment block."""
    seqs = []
    labels = []

    for rec in records:
        group = get_group(rec.id, group_a_prefixes)
        slice_seq = str(rec.seq)[block_aln_start:block_aln_end]
        seqs.append(slice_seq)
        labels.append(f"{rec.id} ({group})")

    # Pairwise distances (mismatch ratio, ignoring gap-gap)
    n_seqs = len(seqs)
    dist_matrix = np.zeros((n_seqs, n_seqs))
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
            dist_matrix[i, j] = dist
            dist_matrix[j, i] = dist

    # dist_matrix already holds the pairwise mismatch ratios; squareform() just
    # converts it to the condensed form linkage() expects (NOT pdist(), which
    # would instead compute Euclidean distances between rows of dist_matrix).
    condensed_dist = squareform(dist_matrix, checks=False)
    Z = linkage(condensed_dist, method='average')

    fig, ax = plt.subplots(figsize=(8, max(5, n_seqs * 0.25)))
    ddata = dendrogram(Z, labels=labels, orientation='right', ax=ax,
                       leaf_font_size=9, color_threshold=0)

    # Clustering runs on distance (mismatch ratio), but display as similarity %
    # (100 x (1 - mismatch ratio)) since that reads more intuitively: higher/
    # further-right = more similar. Axis is flipped so 100% sits on the right.
    ax.xaxis.set_major_formatter(lambda x, pos: f"{100 * (1 - x):.0f}")
    ax.set_xlim(ax.get_xlim()[::-1])

    # Colour y-axis labels
    ylbls = ax.get_ymajorticklabels()
    for lbl in ylbls:
        text = lbl.get_text()
        rec_id = text.split(" (")[0]

        if enrichment_colors and rec_id in enrichment_colors:
            lbl.set_color(enrichment_colors[rec_id])
        elif color_by_element and element_colors and rec_id in element_colors:
            lbl.set_color(element_colors[rec_id])
        else:
            lbl.set_color("tab:blue" if "(A)" in text else "tab:red")

    ax.set_title(f"Local Sequence Similarity ({family}, Region {start_pos}-{end_pos})\nPadding included")
    ax.set_xlabel("Sequence Similarity (%)")

    plt.tight_layout()
    filename = os.path.join(out_dir, f"dendrogram_{family}_region_{start_pos}_{end_pos}.png")
    plt.savefig(filename, dpi=150)
    plt.close()
    print(f"  -> Saved local dendrogram: {filename}")


def main():
    parser = argparse.ArgumentParser(
        description="pLDDT group comparison across an aligned transposase family",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument("--alignment", required=True,
                        help="Path to aligned FASTA (e.g. inputs/alignments/selected_IS481_tpases_aligned.fasta)")
    parser.add_argument("--reference", required=True,
                        help="Sequence ID in the alignment to number positions against (e.g. IS481_transposase)")
    parser.add_argument("--family", required=True,
                        help="Short family label used in output filenames/titles (e.g. IS481)")
    parser.add_argument("--enrichment", default=None,
                        help="Path to tab-separated enrichment file (optional; enables correlation stats "
                             "and --color-by-enrichment)")
    parser.add_argument("--af-dir", default=AF_BASE_DEFAULT,
                        help=f"Directory containing fold_<element>_monomer AlphaFold output folders "
                             f"(default: {AF_BASE_DEFAULT})")
    parser.add_argument("--out-dir", default="outputs/plddt_graphs",
                        help="Base directory to save PNG output into; a {family} subfolder is created "
                             "under it (default: outputs/plddt_graphs)")
    parser.add_argument("--groupings", default=None,
                        help="Path to a groupings file; overrides --groupings-dir lookup")
    parser.add_argument("--groupings-dir", default=GROUPINGS_DIR_DEFAULT,
                        help="Directory containing {family}_groupings.txt files, one Group-A element id "
                             f"per line (default: groupings/ next to this script)")
    parser.add_argument("--region", nargs=2, type=int, action="append", metavar=("START", "END"),
                        dest="regions",
                        help="Reference-position region to plot, e.g. --region 125 175. "
                             "May be passed multiple times. Default: 125 175.")
    parser.add_argument("--color-by-element", action="store_true",
                        help="Color traces and labels by individual elements instead of Group A/B")
    parser.add_argument("--color-by-enrichment", action="store_true",
                        help="Color traces by enrichment value (blue=low, red=high)")
    parser.add_argument("--avg_gaps", action="store_true",
                        help="Fill gap columns with the mean pLDDT of the flanking residues "
                             "(last before and next after the gap) instead of ignoring them")
    args = parser.parse_args()

    if args.color_by_element and args.color_by_enrichment:
        sys.exit("Error: --color-by-element and --color-by-enrichment are mutually exclusive.")

    if args.color_by_enrichment and not args.enrichment:
        sys.exit("Error: --color-by-enrichment requires --enrichment.")

    regions = args.regions or [(125, 175)]
    out_dir = os.path.join(args.out_dir, args.family)
    os.makedirs(out_dir, exist_ok=True)

    group_a_prefixes = load_group_a_prefixes(args.family, args.groupings_dir, args.groupings)

    records = list(SeqIO.parse(args.alignment, "fasta"))
    seq_ids = [rec.id for rec in records]

    ref = next((r for r in records if r.id == args.reference), None)
    if ref is None:
        print(f"Reference '{args.reference}' not found. Available IDs:")
        for r in records:
            print(f"  {r.id}")
        sys.exit(1)

    # Always load raw enrichments for correlation statistics
    raw_enrichments = load_raw_enrichments(args.enrichment, seq_ids)

    # Build per-element colour map using distinct palette
    element_colors = {}
    if args.color_by_element:
        for i, rec in enumerate(records):
            element_colors[rec.id] = DISTINCT_COLORS[i % len(DISTINCT_COLORS)]

    # Build enrichment colour map (for plotting)
    enrichment_colors = {}
    enrichment_norm = None
    enrichment_cmap = None
    if args.color_by_enrichment:
        enrichment_colors, enrichment_norm, enrichment_cmap = load_enrichment_colors(
            args.enrichment, seq_ids)
        unmatched = [sid for sid in seq_ids if sid not in enrichment_colors]
        if unmatched:
            print(f"  Warning: no enrichment value for: {', '.join(unmatched)}")

    for start, end in regions:
        aln_start, aln_end = ungapped_to_alignment(str(ref.seq), start, end)

        # Build reference position array
        ref_positions = []
        pos = sum(1 for c in str(ref.seq)[:aln_start] if c not in ("-", "."))
        for c in str(ref.seq)[aln_start:aln_end]:
            if c not in ("-", "."):
                pos += 1
            ref_positions.append(pos)

        # Figure height must accommodate the legend column (one row per element,
        # plus group-mean rows and, when present, the shading colour-key box below
        # it) as well as the plot itself, or the two legends can overlap/clip when
        # there are many elements.
        n_legend_rows = len(records) + 2  # + Group A/B mean rows
        legend_height = n_legend_rows * 0.28 + 1.5  # inches; +1.5 for shading box/margins
        fig_height = max(5, legend_height)
        fig, ax = plt.subplots(figsize=(max(10, (end - start) * 0.15), fig_height))

        group_colors = {"A": "tab:blue", "B": "tab:red"}
        group_traces = {"A": [], "B": []}

        # Per-element/enrichment mode: thicker, more opaque lines
        use_per_trace = args.color_by_element or args.color_by_enrichment
        lw = 1.5 if use_per_trace else 0.8
        alpha = 0.7 if use_per_trace else 0.3

        for rec in records:
            seq_positions = alignment_to_ungapped_map(str(rec.seq), aln_start, aln_end)
            folder = find_af_folder(rec.id, args.af_dir)
            if folder is None:
                print(rec.id, "is missing")
                continue
            model_idx, ptm = pick_best_model(folder)
            if model_idx is None:
                continue

            plddt = get_plddt(folder, model_idx)
            group = get_group(rec.id, group_a_prefixes)

            # Pick color: enrichment > element > group
            if args.color_by_enrichment and rec.id in enrichment_colors:
                color = enrichment_colors[rec.id]
            elif args.color_by_element:
                color = element_colors[rec.id]
            else:
                color = group_colors[group]

            col_vals = column_plddt(seq_positions, plddt, args.avg_gaps)
            x_vals = []
            y_vals = []
            for i, val in enumerate(col_vals):
                if not np.isnan(val):
                    x_vals.append(ref_positions[i])
                    y_vals.append(val)

            ax.plot(x_vals, y_vals, marker="o", markersize=2, linewidth=lw,
                    alpha=alpha, color=color, label=f"{rec.id} ({group})")

            # Always collect traces for stats
            group_traces[group].append(col_vals)

        # --- Per-element summary table (always useful) ---
        print(f"\n  Overall mean pLDDT per element ({args.family}, region {start}-{end}):")
        element_means = []
        for rec in records:
            folder = find_af_folder(rec.id, args.af_dir)
            if folder is None:
                continue
            model_idx, ptm = pick_best_model(folder)
            if model_idx is None:
                continue
            plddt = get_plddt(folder, model_idx)
            group = get_group(rec.id, group_a_prefixes)
            seq_positions = alignment_to_ungapped_map(str(rec.seq), aln_start, aln_end)
            col_vals = column_plddt(seq_positions, plddt, args.avg_gaps)
            vals = [v for v in col_vals if not np.isnan(v)]

            # --- Map the specific global pLDDT differences ---
            val1 = np.nan
            val2 = np.nan

            if DIFF_POS1 in ref_positions:
                val1 = col_vals[ref_positions.index(DIFF_POS1)]

            if DIFF_POS2 in ref_positions:
                val2 = col_vals[ref_positions.index(DIFF_POS2)]

            diff = val1 - val2
            # --------------------------------------------------

            if vals:
                element_means.append((rec.id, group, np.mean(vals), np.min(vals), ptm, diff))

        element_means.sort(key=lambda x: x[2])
        print(f"  {'Element':<30} {'Group':>5} {'Mean':>8} {'Min':>8} {'pTM':>8} {'Diff(P1-P2)':>12}")
        print(f"  {'-'*30} {'-'*5} {'-'*8} {'-'*8} {'-'*8} {'-'*12}")
        for name, group, mean, mn, ptm, diff in element_means:
            diff_str = f"{diff:>12.1f}" if not np.isnan(diff) else f"{'N/A':>12}"
            print(f"  {name:<30} {group:>5} {mean:>8.1f} {mn:>8.1f} {ptm:>8.3f} {diff_str}")

        # --- Correlation: Diff vs Enrichment ---
        diff_vals = []
        enrich_vals = []
        for name, group, mean, mn, ptm, diff in element_means:
            if not np.isnan(diff) and name in raw_enrichments:
                diff_vals.append(diff)
                enrich_vals.append(raw_enrichments[name])

        if len(diff_vals) > 2:
            r_val, p_val = stats.pearsonr(diff_vals, enrich_vals)
            rho, p_rho = stats.spearmanr(diff_vals, enrich_vals)

            print(f"\n  --- Correlation: Diff(P1-P2) vs Enrichment ---")
            print(f"  N = {len(diff_vals)} matching elements")
            print(f"  Pearson r  = {r_val:>6.3f}  (p-value = {p_val:.2e})")
            print(f"  Spearman ρ = {rho:>6.3f}  (p-value = {p_rho:.2e})")
            print(f"  ----------------------------------------------\n")
        elif raw_enrichments:
            print("\n  [!] Not enough overlapping valid Diff data points to compute correlation.\n")

        sig_legend_patches = []

        # --- Group stats: skip in per-element or enrichment mode ---
        if not use_per_trace:
            # Group mean + std bands
            group_means = {}
            for group, traces in group_traces.items():
                if not traces:
                    continue
                arr = np.array(traces)
                mean = np.nanmean(arr, axis=0)
                std = np.nanstd(arr, axis=0)
                count = np.sum(~np.isnan(arr), axis=0)
                mean[count < 3] = np.nan
                std[count < 3] = np.nan
                group_means[group] = mean

                x = np.array(ref_positions)
                ax.plot(x, mean, linewidth=2.5, color=group_colors[group],
                        label=f"Group {group} mean (n={len(traces)})")
                ax.fill_between(x, mean - std, mean + std,
                                alpha=0.15, color=group_colors[group])

            # Stats: highlight significant regions and trigger dendrograms
            if group_traces["A"] and group_traces["B"]:
                fdr, effect = compute_group_stats(group_traces["A"], group_traces["B"])
                x = np.array(ref_positions)
                n_sig = 0
                n_sig_disordered = 0

                for i in range(len(fdr)):
                    if not np.isnan(fdr[i]) and fdr[i] < SIG_THRESHOLD:
                        n_sig += 1
                        # A significant position where either group's mean pLDDT is
                        # below the disorder threshold gets its own colour, since the
                        # difference there involves a genuinely disordered group.
                        mean_a = group_means["A"][i]
                        mean_b = group_means["B"][i]
                        either_disordered = (
                            (not np.isnan(mean_a) and mean_a < PLDDT_ORDER_CUTOFF) or
                            (not np.isnan(mean_b) and mean_b < PLDDT_ORDER_CUTOFF)
                        )
                        if either_disordered:
                            n_sig_disordered += 1
                            color = "purple"
                        else:
                            color = "green" if effect[i] > 0 else "orange"
                        ax.axvspan(x[i] - 0.5, x[i] + 0.5,
                                   alpha=0.2, color=color, zorder=0)

                ax.set_title(f"Per-residue pLDDT: {args.family}, reference region {start}-{end}")

                if n_sig > 0:
                    sig_legend_patches = [
                        Patch(facecolor="green", alpha=0.4, label="Significant: B more ordered"),
                        Patch(facecolor="orange", alpha=0.4, label="Significant: A more ordered"),
                    ]
                    if n_sig_disordered > 0:
                        sig_legend_patches.append(
                            Patch(facecolor="purple", alpha=0.4,
                                  label=f"Significant: disordered group (pLDDT<{PLDDT_ORDER_CUTOFF:.0f})"))

                # Identify blocks and generate dendrograms
                if n_sig > 0:
                    PADDING = 10
                    MERGE_GAP = 10
                    sig_indices = np.where(~np.isnan(fdr) & (fdr < SIG_THRESHOLD))[0]

                    blocks = []
                    current_block = [sig_indices[0]]
                    for idx in sig_indices[1:]:
                        if idx <= current_block[-1] + MERGE_GAP:
                            current_block.append(idx)
                        else:
                            blocks.append(current_block)
                            current_block = [idx]
                    blocks.append(current_block)

                    for b_idx, block in enumerate(blocks):
                        pad_start = max(0, block[0] - PADDING)
                        pad_end = min(len(ref_positions) - 1, block[-1] + PADDING)

                        ref_start_pos = ref_positions[pad_start]
                        ref_end_pos = ref_positions[pad_end]

                        b_aln_start, b_aln_end = ungapped_to_alignment(
                            str(ref.seq), ref_start_pos, ref_end_pos)

                        plot_local_dendrogram(records, aln_start, aln_end,
                                              b_aln_start, b_aln_end,
                                              ref_start_pos, ref_end_pos,
                                              args.family, out_dir, group_a_prefixes)
            else:
                ax.set_title(f"Per-residue pLDDT: {args.family}, reference region {start}-{end}")
        else:
            # Per-element / enrichment mode: simple title, no stats
            mode = "enrichment" if args.color_by_enrichment else "element"
            ax.set_title(f"Per-residue pLDDT by {mode}: {args.family}, reference region {start}-{end}")

        ax.axhline(y=70, color="grey", linestyle="--", linewidth=0.8)
        ax.axhline(y=50, color="lightgrey", linestyle="--", linewidth=0.8)
        ax.set_xlabel(f"Reference position ({args.reference})")
        ax.set_ylabel("pLDDT")

        # Legend: use colorbar for enrichment mode, normal legend otherwise
        if args.color_by_enrichment and enrichment_norm and enrichment_cmap:
            sm = cm.ScalarMappable(cmap=enrichment_cmap, norm=enrichment_norm)
            sm.set_array([])
            cbar = plt.colorbar(sm, ax=ax, pad=0.02)
            cbar.set_label("Enrichment rank")
            handles, labels = ax.get_legend_handles_labels()
            by_label = dict(zip(labels, handles))
            main_legend = ax.legend(by_label.values(), by_label.keys(),
                      bbox_to_anchor=(1.15, 1), loc="upper left", fontsize=7)
        else:
            handles, labels = ax.get_legend_handles_labels()
            by_label = dict(zip(labels, handles))
            main_legend = ax.legend(by_label.values(), by_label.keys(),
                      bbox_to_anchor=(1.05, 1), loc="upper left", fontsize=9)

        if sig_legend_patches:
            ax.add_artist(main_legend)

        ax.set_ylim(0, 100)
        plt.tight_layout()

        # Separate box for significance-shading colour key, placed under the main
        # legend. Positioned after tight_layout() (using a render pass to measure
        # the main legend's actual on-canvas extent) so the gap between the two
        # boxes stays small and consistent regardless of figure size or element count.
        if sig_legend_patches:
            fig.canvas.draw()
            bbox_disp = main_legend.get_window_extent()
            gap_px = 8
            anchor_disp = (bbox_disp.x0, bbox_disp.y0 - gap_px)
            anchor_fig = fig.transFigure.inverted().transform(anchor_disp)
            ax.legend(handles=sig_legend_patches,
                      bbox_to_anchor=anchor_fig,
                      bbox_transform=fig.transFigure,
                      loc="upper left", fontsize=8,
                      title="Shading", title_fontsize=8)

        mode_tag = ""
        if args.color_by_element:
            mode_tag = "_by_element"
        elif args.color_by_enrichment:
            mode_tag = "_by_enrichment"

        out_path = os.path.join(
            out_dir, f"plddt_{args.family}_region_{start}_{end}{mode_tag}.png")
        plt.savefig(out_path, dpi=150, bbox_inches="tight")
        print(f"  -> Saved: {out_path}")
        plt.close(fig)


if __name__ == "__main__":
    main()
