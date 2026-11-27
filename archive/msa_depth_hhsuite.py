#!/usr/bin/env python3
"""
Compute AlphaFold3 MSA depth (Neff via HH-suite) per element and test it
against the groupings.

Uses hhfilter + hhmake instead of manual clustering (avoids the partial-
overlap bug in the greedy-clustering version). Reads the unpaired MSA
a3m file from each fold_{id}_monomer/msas/ folder.

Requires hhfilter and hhmake on PATH (HH-suite).
"""

import argparse
import glob
import os
import re
import subprocess
import sys
import tempfile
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


def query_length(a3m_path):
    """Length of the first (query) sequence, ignoring lowercase insertions."""
    seq = []
    with open(a3m_path) as fh:
        started = False
        for line in fh:
            if line.startswith(">"):
                if started:
                    break
                started = True
                continue
            seq.append(line.strip())
    full = "".join(seq)
    return sum(1 for c in full if not c.islower())


def run_hhsuite(a3m_path, identity, tmp_dir):
    """Run hhfilter -> hhmake, return Neff as reported by hhmake."""
    filtered = os.path.join(tmp_dir, "filtered.a3m")
    hhm = os.path.join(tmp_dir, "out.hhm")

    subprocess.run(
        ["hhfilter", "-i", a3m_path, "-o", filtered, "-id", str(identity)],
        check=True, capture_output=True, text=True,
    )
    subprocess.run(
        ["hhmake", "-i", filtered, "-o", hhm],
        check=True, capture_output=True, text=True,
    )

    with open(hhm) as fh:
        for line in fh:
            m = re.match(r"^NEFF\s+([\d.]+)", line)
            if m:
                return float(m.group(1))
    return None


def main():
    ap = argparse.ArgumentParser(description="MSA depth (hhsuite Neff) vs groupings")
    ap.add_argument("--family", required=True)
    ap.add_argument("--af-dir", default=os.path.expanduser("~/Downloads"))
    ap.add_argument("--alignment", default=None,
                     help="Optional fasta alignment to source the element list from, "
                          "instead of globbing fold_*_monomer folders")
    ap.add_argument("--groupings-dir", default="groupings")
    ap.add_argument("--identity", type=int, default=80,
                     help="hhfilter -id value (percent, default 80)")
    args = ap.parse_args()

    for tool in ("hhfilter", "hhmake"):
        if subprocess.run(["which", tool], capture_output=True).returncode != 0:
            sys.exit(f"'{tool}' not found on PATH — activate your hhsuite env first.")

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
    for n_el, stem in enumerate(elements, 1):
        log(f"[{n_el}/{len(elements)}] {stem}: starting")
        folder = find_af_folder(stem, args.af_dir)
        if folder is None:
            log(f"  [!] {stem}: no AF folder")
            continue

        a3m_path = find_unpaired_msa(folder)
        if a3m_path is None:
            log(f"  [!] {stem}: no unpaired MSA a3m found in {folder}/msas")
            continue

        qlen = query_length(a3m_path)
        with tempfile.TemporaryDirectory() as tmp_dir:
            try:
                neff = run_hhsuite(a3m_path, args.identity, tmp_dir)
            except subprocess.CalledProcessError as e:
                log(f"  [!] {stem}: hhsuite failed — {e.stderr.strip()[:200]}")
                continue

        if neff is None:
            log(f"  [!] {stem}: could not parse NEFF from hhmake output")
            continue

        log(f"  {stem}: qlen={qlen}  neff={neff:.2f}")
        rows.append({
            "element": stem,
            "group": "A" if stem.lower() in group_a else "B",
            "qlen": qlen,
            "neff": neff,
            "neff_per_len": neff / qlen if qlen else np.nan,
        })

    if not rows:
        sys.exit("No MSAs processed. Check --af-dir and that msas/ exists under fold_* folders.")

    rows.sort(key=lambda r: (r["group"], -r["neff"]))
    print(f"\n  {'Element':<22} {'Grp':>3} {'Len':>5} {'Neff':>8} {'Neff/L':>8}")
    print("  " + "-" * 50)
    for r in rows:
        print(f"  {r['element']:<22} {r['group']:>3} {r['qlen']:>5} "
              f"{r['neff']:>8.2f} {r['neff_per_len']:>8.3f}")

    print(f"\n  Group A (n={sum(r['group']=='A' for r in rows)}) vs "
          f"Group B (n={sum(r['group']=='B' for r in rows)})")
    print(f"  {'Metric':<14} {'A mean':>10} {'B mean':>10} {'U p':>10}")
    print("  " + "-" * 48)
    for met in ("neff", "neff_per_len"):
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