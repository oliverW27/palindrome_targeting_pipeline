#!/usr/bin/env python3
"""
Compute AlphaFold3 MSA depth (Neff via NEFFy) per element and test it
against the groupings.

Neff = number of effective sequences: each sequence is weighted by
1 / (number of sequences with >= threshold identity to it, itself included),
and the weights are summed (NEFFy defaults: symmetric identity, query gap
columns omitted). Reported raw, and normalised by sqrt(L) and L, where L is
the number of query match columns. Reads the unpaired MSA a3m file from each
fold_{id}_monomer/msas/ folder.

Results are written to a TSV as they are computed; rerunning skips elements
already in it (pass --recompute to ignore it). ~50 s per MSA of ~17k seqs.

Requires: pip install neffy   (installed in the `palindrome` conda env)
Previous HH-suite (hhfilter + hhmake NEFF) version: archive/msa_depth_hhsuite.py
"""

import argparse
import csv
import glob
import os
import sys
import time

import numpy as np
from scipy import stats

GROUP_A_FALLBACK = {"iserh2", "iserh4", "is30", "is18"}

_T0 = time.time()


def log(msg):
    """Timestamped, flushed progress line."""
    print(f"  [{time.time() - _T0:7.1f}s] {msg}", flush=True)


def load_group_a(family, groupings_dir):
    path = os.path.join(groupings_dir, f"{family}_groupings.txt")
    if not os.path.exists(path):
        print(f"  Warning: no groupings file at {path}; using fallback.")
        return set(GROUP_A_FALLBACK)
    ids = set()
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line and not line.startswith("#"):
                ids.add(line.lower())
    return ids


def bare_id(seq_id):
    name = seq_id.lower()
    for suffix in ("_transposase", "_tpase"):
        if name.endswith(suffix):
            name = name[: -len(suffix)]
    return name


def find_af_folder(element, af_base):
    name = element.lower()
    for stem in (f"{name}_tpase", f"{name}_transposase", name):
        folder = os.path.join(af_base, f"fold_{stem}_monomer")
        if os.path.isdir(folder):
            return folder
    return None


def find_unpaired_msa(folder):
    """Find the unpaired-MSA a3m file for chain A in a fold_*_monomer/msas dir."""
    msa_dir = os.path.join(folder, "msas")
    candidates = glob.glob(os.path.join(msa_dir, "*unpaired*chains_a*.a3m"))
    if not candidates:
        # fall back to any unpaired a3m, then any a3m at all
        candidates = glob.glob(os.path.join(msa_dir, "*unpaired*.a3m"))
    if not candidates:
        candidates = glob.glob(os.path.join(msa_dir, "*.a3m"))
    return sorted(candidates)[0] if candidates else None


def run_neffy(a3m_path, threshold):
    """Return (L, depth, raw Neff) from NEFFy, with no length normalisation."""
    import neffy
    L, depth, neff = neffy.compute_neff(
        file=a3m_path,
        threshold=threshold,
        norm=neffy.Normalization.No_Normalization,
    )
    return int(L), int(depth), float(neff)


FIELDS = ["element", "group", "qlen", "depth", "neff", "neff_sqrt_len",
          "neff_per_len", "threshold", "msa"]


def load_cache(path, threshold):
    """Previously computed rows at this threshold, keyed by element."""
    if not os.path.exists(path):
        return {}
    cache = {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if abs(float(r["threshold"]) - threshold) > 1e-9:
                continue
            for k in ("qlen", "depth"):
                r[k] = int(r[k])
            for k in ("neff", "neff_sqrt_len", "neff_per_len", "threshold"):
                r[k] = float(r[k])
            cache[r["element"]] = r
    return cache


def main():
    ap = argparse.ArgumentParser(description="MSA depth (NEFFy Neff) vs groupings")
    ap.add_argument("--family", required=True)
    ap.add_argument("--af-dir", default=os.path.expanduser("~/Downloads"))
    ap.add_argument("--alignment", default=None,
                     help="Optional fasta alignment to source the element list from, "
                          "instead of globbing fold_*_monomer folders")
    ap.add_argument("--groupings-dir", default="groupings")
    ap.add_argument("--identity", type=int, default=80,
                     help="sequence identity threshold for weighting (percent, default 80)")
    ap.add_argument("--out", default=None,
                     help="results TSV (default: results/msa_depth_{family}_id{identity}.tsv)")
    ap.add_argument("--recompute", action="store_true",
                     help="ignore existing results TSV and recompute everything")
    args = ap.parse_args()

    try:
        import neffy  # noqa: F401
    except ImportError:
        sys.exit("neffy not installed — `pip install neffy` (or activate the palindrome env).")

    threshold = args.identity / 100.0
    out_path = args.out or os.path.join(
        "results", f"msa_depth_{args.family}_id{args.identity}.tsv")
    os.makedirs(os.path.dirname(out_path) or ".", exist_ok=True)
    cache = {} if args.recompute else load_cache(out_path, threshold)
    if cache:
        log(f"{len(cache)} elements already in {out_path}; skipping those")

    group_a = load_group_a(args.family, args.groupings_dir)

    if args.alignment:
        from Bio import SeqIO
        elements = [bare_id(r.id) for r in SeqIO.parse(args.alignment, "fasta")]
    else:
        elements = []
        for folder in sorted(glob.glob(os.path.join(args.af_dir, "fold_*_monomer"))):
            stem = os.path.basename(folder)[len("fold_"):-len("_monomer")]
            for suffix in ("_tpase", "_transposase"):
                if stem.endswith(suffix):
                    stem = stem[: -len(suffix)]
                    break
            elements.append(stem)

    log(f"{len(elements)} elements to process: {elements}")

    rows = []
    new_file = args.recompute or not os.path.exists(out_path)
    out_fh = open(out_path, "w" if new_file else "a", newline="")
    writer = csv.DictWriter(out_fh, fieldnames=FIELDS, delimiter="\t")
    if new_file:
        writer.writeheader()

    for n_el, stem in enumerate(elements, 1):
        group = "A" if stem.lower() in group_a else "B"
        if stem in cache:
            row = cache[stem]
            row["group"] = group  # groupings may have changed since caching
            rows.append(row)
            continue
        log(f"[{n_el}/{len(elements)}] {stem}: starting")
        folder = find_af_folder(stem, args.af_dir)
        if folder is None:
            log(f"  [!] {stem}: no AF folder")
            continue

        a3m_path = find_unpaired_msa(folder)
        if a3m_path is None:
            log(f"  [!] {stem}: no unpaired MSA a3m found in {folder}/msas")
            continue

        t0 = time.time()
        try:
            qlen, depth, neff = run_neffy(a3m_path, threshold)
        except RuntimeError as e:
            log(f"  [!] {stem}: NEFFy failed — {str(e)[:200]}")
            continue

        row = {
            "element": stem,
            "group": group,
            "qlen": qlen,
            "depth": depth,
            "neff": neff,
            "neff_sqrt_len": neff / np.sqrt(qlen) if qlen else np.nan,
            "neff_per_len": neff / qlen if qlen else np.nan,
            "threshold": threshold,
            "msa": a3m_path,
        }
        log(f"  {stem}: qlen={qlen}  depth={depth}  neff={neff:.1f}  "
            f"neff/sqrtL={row['neff_sqrt_len']:.2f}  ({time.time() - t0:.0f}s)")
        writer.writerow(row)
        out_fh.flush()
        rows.append(row)

    out_fh.close()
    log(f"results written to {out_path}")

    if not rows:
        sys.exit("No MSAs processed. Check --af-dir and that msas/ exists under fold_* folders.")

    rows.sort(key=lambda r: (r["group"], -r["neff"]))
    print(f"\n  {'Element':<22} {'Grp':>3} {'Len':>5} {'Depth':>7} {'Neff':>9} "
          f"{'Neff/sqrtL':>10} {'Neff/L':>8}")
    print("  " + "-" * 70)
    for r in rows:
        print(f"  {r['element']:<22} {r['group']:>3} {r['qlen']:>5} {r['depth']:>7} "
              f"{r['neff']:>9.1f} {r['neff_sqrt_len']:>10.2f} {r['neff_per_len']:>8.3f}")

    print(f"\n  Group A (n={sum(r['group']=='A' for r in rows)}) vs "
          f"Group B (n={sum(r['group']=='B' for r in rows)})")
    print(f"  {'Metric':<14} {'A mean':>10} {'B mean':>10} {'U p':>10}")
    print("  " + "-" * 48)
    for met in ("neff", "neff_sqrt_len", "neff_per_len", "depth"):
        a = [r[met] for r in rows if r["group"] == "A"]
        b = [r[met] for r in rows if r["group"] == "B"]
        if len(a) >= 3 and len(b) >= 3:
            _, p = stats.mannwhitneyu(a, b, alternative="two-sided")
            print(f"  {met:<14} {np.mean(a):>10.3f} {np.mean(b):>10.3f} "
                  f"{p:>10.4f}{' *' if p < 0.05 else ''}")
        else:
            print(f"  {met:<14} {np.mean(a) if a else float('nan'):>10.3f} "
                  f"{np.mean(b) if b else float('nan'):>10.3f} {'n too low':>10}")
    log("done")


if __name__ == "__main__":
    main()