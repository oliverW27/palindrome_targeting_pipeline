#!/usr/bin/env python3
"""
Build a symmetric all-vs-all TM-score matrix from a Foldseek-style .m8 file and
render it as a clustered heatmap (seaborn clustermap: heatmap + row/col dendrograms).

Not directly part of the TA/palindrome disorder analysis, but kept in this
project because it feeds the same paper (overall structural similarity survey
across the transposase family set).

Input format (--input)
-----------------------
Tab-separated, no header, one row per pairwise hit, columns:
    query  target  alntmscore  lddt  alnlen  qlen  tlen  pident  evalue

This is Foldseek's all-vs-all/easy-search TM-align output format. Element
names are expected as "fold_{element}_tpase_monomer_model_{n}" (AlphaFold
folder naming convention) and are cleaned to a bare upper-case element name
for axis labels; anything not matching that pattern is left as-is.

To regenerate the .m8 from a folder of AlphaFold monomer CIF models with
Foldseek:
    foldseek createdb  models/  models_db
    foldseek search    models_db models_db aln_db tmp --alignment-type 1
    foldseek convertalis models_db models_db aln_db all_vs_all.m8 \\
        --format-output "query,target,alntmscore,lddt,alnlen,qlen,tlen,pident,evalue"

Selecting elements (--family / --enrichment)
---------------------------------------------
If an enrichment file exists at inputs/enrichment/{family}_enrichment.txt
(or one is given explicitly via --enrichment), the clustermap is restricted
to only the elements listed there (matched case-insensitively against the
cleaned element names), instead of every element in the .m8 file.
Enrichment file format: tab-separated "{element_id}<TAB>{value}", one
element per line; lines starting with "#" are ignored (same format used by
plddt_disorder.py).

Output
------
A single clustermap PNG (--output), symmetric TM-score matrix (max score per
pair), diagonal fixed at 1.0.
"""

import argparse
import os
import re
import sys

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

COLS = ["query", "target", "alntmscore", "lddt", "alnlen", "qlen", "tlen", "pident", "evalue"]
NAME_RE = re.compile(r"fold_(.+?)_tpase_monomer_model_\d+")


def clean_name(s):
    """'fold_is26_tpase_monomer_model_0' -> 'IS26'."""
    m = NAME_RE.match(s)
    if m:
        return m.group(1).upper().replace("_", "-")
    return s


def load_enrichment_elements(filepath):
    """Read an enrichment file and return the set of lower-case element ids it lists."""
    elements = set()
    with open(filepath) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            elements.add(line.split("\t")[0].strip().lower())
    return elements


def build_tm_matrix(df):
    elements = sorted(set(df["query"]) | set(df["target"]))
    idx = {e: i for i, e in enumerate(elements)}
    n = len(elements)

    tm_matrix = np.zeros((n, n))
    np.fill_diagonal(tm_matrix, 1.0)

    for _, row in df.iterrows():
        i, j = idx[row["query"]], idx[row["target"]]
        score = row["alntmscore"]
        tm_matrix[i, j] = max(tm_matrix[i, j], score)
        tm_matrix[j, i] = max(tm_matrix[j, i], score)

    return pd.DataFrame(tm_matrix, index=elements, columns=elements)


def main():
    parser = argparse.ArgumentParser(
        description="Cluster transposase structures by all-vs-all TM-score",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument("--input", default="inputs/all_vs_all.m8",
                        help="Foldseek-style .m8 all-vs-all file (default: inputs/all_vs_all.m8)")
    parser.add_argument("--output", default="outputs/tpase_tmscore_clustermap.png",
                        help="Output clustermap PNG path (default: outputs/tpase_tmscore_clustermap.png)")
    parser.add_argument("--title", default="tpase TM-score",
                        help="Plot title (default: 'tpase TM-score')")
    parser.add_argument("--family", default=None,
                        help="Family label used to auto-locate an enrichment file at "
                             "inputs/enrichment/{family}_enrichment.txt, if present")
    parser.add_argument("--enrichment", default=None,
                        help="Path to a tab-separated enrichment file restricting the clustermap "
                             "to only the listed elements. Overrides --family auto-detection.")
    args = parser.parse_args()

    df = pd.read_csv(args.input, sep="\t", header=None, names=COLS)
    df["query"] = df["query"].apply(clean_name)
    df["target"] = df["target"].apply(clean_name)

    enrichment_path = args.enrichment
    if enrichment_path is None and args.family:
        candidate = os.path.join("inputs", "enrichment", f"{args.family}_enrichment.txt")
        if os.path.exists(candidate):
            enrichment_path = candidate

    if enrichment_path:
        wanted = load_enrichment_elements(enrichment_path)
        all_elements = sorted(set(df["query"]) | set(df["target"]))
        keep = {e for e in all_elements if e.lower() in wanted}
        missing = wanted - {e.lower() for e in keep}
        if missing:
            print(f"  Warning: no TM-score data for enrichment elements: {', '.join(sorted(missing))}")
        if not keep:
            sys.exit(f"Error: no elements from {enrichment_path} were found in {args.input}.")
        df = df[df["query"].isin(keep) & df["target"].isin(keep)]
        print(f"Restricting to {len(keep)} elements from {enrichment_path}")

    tm_df = build_tm_matrix(df)

    print(f"Generating clustermap for {len(tm_df)} elements...")
    g = sns.clustermap(
        tm_df,
        cmap="YlOrRd",
        vmin=0,
        vmax=1,
        figsize=(20, 18),
        linewidths=0.15,
        method="average",
        metric="euclidean",
        dendrogram_ratio=(0.18, 0.18),
    )

    plt.setp(g.ax_heatmap.get_xticklabels(), rotation=90, fontsize=8)
    plt.setp(g.ax_heatmap.get_yticklabels(), fontsize=8)

    g.ax_heatmap.set_xlabel("")
    g.ax_heatmap.set_ylabel("")
    g.cax.set_visible(False)
    g.fig.subplots_adjust(left=0.05, right=0.95, bottom=0.08, top=0.92)
    g.fig.suptitle(args.title, y=0.98, fontsize=18)

    plt.savefig(args.output, dpi=300, bbox_inches="tight", pad_inches=0.5)
    plt.close()
    print(f"-> Saved: {args.output}")


if __name__ == "__main__":
    main()
