#!/usr/bin/env python3
"""Domain count vs AFragmenter threshold across the whole family.

Per element: sweep threshold 0..30 (step 2), min_size and resolution fixed,
count AFragmenter domains. Then derive two threshold-independent indices:
  mean_count     = mean domain count over the sweep
  collapse_thr   = first threshold at which it drops to a single domain
Plots all curves coloured by group, compares indices A vs B (Mann-Whitney),
writes a stats table. Reads *_full_data_0.json from inputs/jsons/.
    python threshold_sweep.py
"""
import csv
import glob
import json
import os
import re
import tempfile

import numpy as np
import matplotlib.pyplot as plt
from afragmenter import AFragmenter

try:
    from scipy.stats import mannwhitneyu
    HAVE_SCIPY = True
except ImportError:
    HAVE_SCIPY = False

# label -> group (A = palindrome targeter, B = not). Files found by glob.
ELEMENTS = {
    "ISAs2": "B", "IS30": "A", "ISSpn8": "B", "ISErh2": "A", "is1630": "A", "ISSag3": "B"
}
RESOLUTION = 0.7
MIN_SIZE = 20
THRESHOLDS = np.arange(0, 10, 0.5)   # 0, 2, 4, ..., 30
JSON_DIR = "inputs/jsons"
GROUP_COLOR = {"A": "tab:blue", "B": "tab:red"}
OUT_PNG = "threshold_sweep_all.png"
OUT_CSV = "decoupling_indices.csv"


def find_json(label):
    key = label.lower()
    hits = (glob.glob(f"{JSON_DIR}/*{key}*full_data_0.json")
            or glob.glob(f"{JSON_DIR}/*{key}*full_data*.json"))
    if not hits:
        raise FileNotFoundError(f"no full_data json for {label} in {JSON_DIR}")
    return sorted(hits)[0]


def load_pae(path):
    with open(path) as f:
        d = json.load(f)
    if isinstance(d, list):
        d = d[0]
    for k in ("pae", "predicted_aligned_error"):
        if k in d:
            return np.asarray(d[k], dtype=float)
    raise KeyError(f"no PAE matrix in {path}")


def count_domains(pae, threshold):
    af = AFragmenter(pae, threshold=float(threshold))
    result = af.cluster(resolution=RESOLUTION, min_size=MIN_SIZE)
    tmp = tempfile.NamedTemporaryFile(mode="w", suffix=".csv", delete=False).name
    try:
        result.save_result(tmp)
        with open(tmp) as f:
            return sum(1 for row in csv.reader(f) if re.search(r"\d+-\d+", " ".join(row)))
    finally:
        os.remove(tmp)


def indices(curve):
    # mean count, and first threshold where the curve hits 1 (else the last threshold)
    arr = np.array(curve, dtype=float)
    mean_count = float(np.nanmean(arr))
    ones = np.where(arr <= 1)[0]
    collapse = float(THRESHOLDS[ones[0]]) if len(ones) else float(THRESHOLDS[-1])
    return mean_count, collapse


def main():
    curves, rows = {}, []
    for lab, grp in ELEMENTS.items():
        try:
            pae = load_pae(find_json(lab))
        except Exception as e:
            print(f"!! {lab}: {e}")
            continue
        curve = []
        for t in THRESHOLDS:
            try:
                curve.append(count_domains(pae, t))
            except Exception as e:
                print(f"{lab} threshold {t}: {e}")
                curve.append(np.nan)
        curves[lab] = (grp, curve)
        mc, col = indices(curve)
        rows.append({"element": lab, "group": grp,
                     "mean_count": round(mc, 3), "collapse_thr": col})
        print(f"{lab:10s} {grp}  mean {mc:.2f}  collapse {col:.0f}  {curve}")

    # indices table
    with open(OUT_CSV, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["element", "group", "mean_count", "collapse_thr"])
        w.writeheader()
        w.writerows(rows)
    print(f"\nwrote {OUT_CSV}")

    # group comparison
    for key in ("mean_count", "collapse_thr"):
        a = [r[key] for r in rows if r["group"] == "A"]
        b = [r[key] for r in rows if r["group"] == "B"]
        if a and b:
            print(f"\n{key}:  A median {np.median(a):.2f} (n={len(a)})  |  "
                  f"B median {np.median(b):.2f} (n={len(b)})")
            if HAVE_SCIPY and len(a) > 1 and len(b) > 1:
                u, p = mannwhitneyu(a, b, alternative="two-sided")
                print(f"   Mann-Whitney U={u:.1f}  p={p:.4f}")

    # figure: all curves coloured by group (one legend entry per group)
    plt.figure(figsize=(8, 5))
    seen = set()
    for lab, (grp, curve) in curves.items():
        plt.plot(THRESHOLDS, curve, marker="o", ms=3, alpha=0.7,
                 color=GROUP_COLOR[grp],
                 label=f"Group {grp}" if grp not in seen else None)
        seen.add(grp)
    plt.xlabel("AFragmenter threshold")
    plt.ylabel("Number of domains")
    plt.title(f"Domain count vs threshold (min_size={MIN_SIZE}, resolution={RESOLUTION})")
    plt.legend()
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(OUT_PNG, dpi=200)
    print(f"wrote {OUT_PNG}")


if __name__ == "__main__":
    main()