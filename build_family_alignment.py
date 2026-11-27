#!/usr/bin/env python3
"""
Align a chosen subset of transposase sequences with MAFFT: take the records
listed in a selection file out of one or more FASTA files and run
`mafft --auto` on just those.

Adapted from ../cluster_IS_seqs/vis_alignment.py (which produced the
selected_*_tpases_aligned.fasta files), with the hardcoded element set
replaced by a selection file.

Inputs
------
  --fasta FILE (repeatable)
      Source FASTA(s), e.g. inputs/tpase_fastas/IS3.fasta. Headers like
      '>IS103_transposase length=410aa'. If an ID occurs in several files,
      the first file given wins.
  --selected FILE
      One sequence ID per line, e.g. IS103_transposase; '#' comments and
      blank lines ignored. A bare element name (IS103) also matches
      IS103_transposase. Output order follows this file.

Outputs
-------
  {stem}_tpases.fasta          the selected, unaligned sequences
  {stem}_tpases_aligned.fasta  MAFFT --auto alignment
  where {stem} is selected_{X} for a selection file SELECTED_{X}.txt, written
  to --outdir (default inputs/alignments). Existing files are not
  overwritten unless --force is given.

Requires mafft on PATH and Biopython.

Usage
-----
    python build_family_alignment.py \\
        --fasta inputs/tpase_fastas/IS3.fasta \\
        --selected inputs/selected/SELECTED_IS3.txt
"""

import argparse
import os
import re
import subprocess
import sys

from Bio import SeqIO

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DEFAULT_OUTDIR = os.path.join(SCRIPT_DIR, "inputs", "alignments")


def get_is_name(rec):
    return rec.id.split("_transposase")[0]


def load_selected(path):
    selected = []
    with open(path) as f:
        for line in f:
            line = line.split("#")[0].strip()
            if line and line not in selected:
                selected.append(line)
    return selected


def output_stem(selected_path):
    base = os.path.splitext(os.path.basename(selected_path))[0]
    m = re.match(r"selected_(.+)", base, re.IGNORECASE)
    return f"selected_{m.group(1)}" if m else base


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--fasta", action="append", required=True,
                    help="source FASTA (repeatable)")
    ap.add_argument("--selected", required=True,
                    help="file listing the sequence IDs to align")
    ap.add_argument("--outdir", default=DEFAULT_OUTDIR,
                    help="output directory (default inputs/alignments)")
    ap.add_argument("--force", action="store_true",
                    help="overwrite existing output files")
    args = ap.parse_args()

    selected = load_selected(args.selected)
    wanted = set(selected)

    records = {}
    for path in args.fasta:
        for rec in SeqIO.parse(path, "fasta-pearson"):
            for key in (rec.id, get_is_name(rec)):
                if key in wanted and key not in records:
                    records[key] = rec

    missing = [s for s in selected if s not in records]
    if missing:
        print(f"WARNING — missing: {missing}", file=sys.stderr)

    chosen = [records[s] for s in selected if s in records]
    if len(chosen) < 2:
        sys.exit(f"Need at least 2 sequences to align, found {len(chosen)}")
    print(f"Selected {len(chosen)} of {len(selected)} listed sequences")

    stem = output_stem(args.selected)
    os.makedirs(args.outdir, exist_ok=True)
    unaligned = os.path.join(args.outdir, f"{stem}_tpases.fasta")
    aligned = os.path.join(args.outdir, f"{stem}_tpases_aligned.fasta")
    if not args.force:
        for p in (unaligned, aligned):
            if os.path.exists(p):
                sys.exit(f"{p} already exists (use --force to overwrite)")

    SeqIO.write(chosen, unaligned, "fasta")
    print(f"Saved {unaligned}")

    print("Running MAFFT...")
    with open(aligned, "w") as out:
        subprocess.run(["mafft", "--auto", unaligned], stdout=out,
                       stderr=subprocess.DEVNULL, check=True)
    print(f"Saved {aligned}")


if __name__ == "__main__":
    main()
