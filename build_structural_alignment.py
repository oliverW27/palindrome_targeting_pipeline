#!/usr/bin/env python3
"""
Build a structure-based multiple alignment FASTA for a set of elements from
their AlphaFold3 models, for use as --alignment in plddt_disorder.py,
family_dendrogram.py etc. in place of the MAFFT sequence alignment.

Method (centre-star): every element's best-pTM model is TM-aligned to the
--reference element's model, then the pairwise alignments are merged on the
reference's residues. Generalised from the Mos1-frame scripts in
../tpase_3d_alignments/tpase_alignment_data/IS5_workflow
(2_structural_alignment/run_tmalign.py + 3_extract_residues/
build_mos1_frame_alignment.py). Unlike build_mos1_frame_alignment.py, residues
with no reference counterpart are KEPT, as insertion columns, so every row
still holds the element's complete sequence. plddt_disorder.py relies on this:
it numbers residues by counting the non-gap characters in each row.

Caveat: columns are only structurally meaningful relative to the reference.
Two elements' residues share a column because both were superposed onto the
same reference residue. Residues in insertion columns (no reference
counterpart) are left-justified within their insertion block and are not
aligned to each other.

Inputs
------
  --selected FILE
      Sequence IDs, one per line (e.g. IS1397_transposase), '#' comments
      allowed: the same format as build_family_alignment.py. Output order
      follows this file, with the reference first.
  --reference ID
      One of the IDs; its model is the hub every element is aligned to.
  --af-dir DIR (default ~/Downloads)
      AlphaFold3 folders named fold_{id_lowercase, transposase->tpase}_monomer,
      the same layout as plddt_disorder.py. The highest-pTM model is used.

Output
------
  {outdir}/{stem}_tpases_struct_aligned.fasta, where {stem} is selected_{X}
  for a selection file SELECTED_{X}.txt. The sequences are read from the
  model CIFs. Per-element TM-scores are printed as a quality check.

Requires the TMalign binary (default bin/TMalign next to this script) and
Biopython.

Usage
-----
    python build_structural_alignment.py \\
        --selected inputs/selected/SELECTED_IS3.txt \\
        --reference IS1397_transposase
"""

import argparse
import os
import re
import subprocess
import sys

from family_dendrogram_structural import find_af_folder, pick_best_model_cif

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DEFAULT_OUTDIR = os.path.join(SCRIPT_DIR, "inputs", "alignments")
TMALIGN_DEFAULT = os.path.join(SCRIPT_DIR, "bin", "TMalign")
AF_BASE_DEFAULT = os.path.expanduser("~/Downloads")

TM_SCORE_RE = re.compile(r"TM-score=([\d.]+)")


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


def run_tmalign_pair(element_cif, ref_cif, tmalign_bin):
    """TM-align element onto reference. Returns (element_aligned,
    reference_aligned, TM-score normalised by reference length)."""
    result = subprocess.run([tmalign_bin, element_cif, ref_cif, "-outfmt", "1"],
                            capture_output=True, text=True)
    if result.returncode != 0:
        sys.exit(f"Error: TMalign failed on {element_cif}:\n{result.stderr}")

    headers, seqs = [], []
    for line in result.stdout.splitlines():
        if line.startswith(">"):
            headers.append(line)
            seqs.append("")
        elif seqs and line and not line.startswith(("#", "$$$$", "Total")):
            seqs[-1] += line.strip()
    if len(seqs) != 2:
        sys.exit(f"Error: could not parse TMalign output for {element_cif}")

    tm_ref = float(TM_SCORE_RE.search(headers[1]).group(1))
    return seqs[0], seqs[1], tm_ref


def split_on_reference(elem_aln, ref_aln, ref_len):
    """For each reference residue i, the element residue (or '-') aligned to
    it, plus the element residues inserted before reference residue i
    (slot ref_len holds residues after the last reference residue)."""
    matched = ["-"] * ref_len
    inserts = [""] * (ref_len + 1)
    i = 0
    for e, r in zip(elem_aln, ref_aln):
        if r == "-":
            if e != "-":
                inserts[i] += e
        else:
            matched[i] = e
            i += 1
    return matched, inserts


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--selected", required=True,
                    help="file listing the sequence IDs to align")
    ap.add_argument("--reference", required=True,
                    help="sequence ID whose structure is the alignment hub")
    ap.add_argument("--af-dir", default=AF_BASE_DEFAULT,
                    help="AlphaFold3 output directory (default ~/Downloads)")
    ap.add_argument("--tmalign", default=TMALIGN_DEFAULT,
                    help="TMalign binary (default bin/TMalign)")
    ap.add_argument("--outdir", default=DEFAULT_OUTDIR,
                    help="output directory (default inputs/alignments)")
    ap.add_argument("--force", action="store_true",
                    help="overwrite an existing output file")
    args = ap.parse_args()

    selected = load_selected(args.selected)
    if args.reference in selected:
        selected.remove(args.reference)
    ids = [args.reference] + selected

    cifs = {}
    for sid in ids:
        folder = find_af_folder(sid, args.af_dir)
        cif = pick_best_model_cif(folder) if folder else None
        if cif is None:
            if sid == args.reference:
                sys.exit(f"Error: no AlphaFold model for reference {sid} in {args.af_dir}")
            print(f"WARNING — no AlphaFold model for {sid}, skipping", file=sys.stderr)
            continue
        cifs[sid] = cif
    ids = [sid for sid in ids if sid in cifs]
    if len(ids) < 2:
        sys.exit("Need at least 2 structures to align")

    stem = output_stem(args.selected)
    os.makedirs(args.outdir, exist_ok=True)
    out_path = os.path.join(args.outdir, f"{stem}_tpases_struct_aligned.fasta")
    if os.path.exists(out_path) and not args.force:
        sys.exit(f"{out_path} already exists (use --force to overwrite)")

    ref_cif = cifs[args.reference]
    ref_seq = None
    pairs = {}
    print(f"Reference: {args.reference}")
    for sid in ids[1:]:
        elem_aln, ref_aln, tm = run_tmalign_pair(cifs[sid], ref_cif, args.tmalign)
        this_ref = ref_aln.replace("-", "")
        if ref_seq is None:
            ref_seq = this_ref
        elif this_ref != ref_seq:
            sys.exit("Error: reference sequence differs between TMalign runs")
        pairs[sid] = split_on_reference(elem_aln, ref_aln, len(ref_seq))
        print(f"  {sid:<28} TM-score (norm. by reference) = {tm:.3f}")

    # Width of each insertion block = longest insertion any element has there
    ref_len = len(ref_seq)
    widths = [max(len(pairs[sid][1][k]) for sid in pairs) for k in range(ref_len + 1)]

    rows = {}
    for sid in ids:
        if sid == args.reference:
            matched, inserts = list(ref_seq), [""] * (ref_len + 1)
        else:
            matched, inserts = pairs[sid]
        parts = []
        for k in range(ref_len + 1):
            parts.append(inserts[k].ljust(widths[k], "-"))
            if k < ref_len:
                parts.append(matched[k])
        rows[sid] = "".join(parts)

    with open(out_path, "w") as f:
        for sid in ids:
            n_res = len(rows[sid].replace("-", ""))
            f.write(f">{sid} length={n_res}aa\n")
            seq = rows[sid]
            f.write("".join(seq[i:i + 60] + "\n" for i in range(0, len(seq), 60)))
    print(f"Saved {out_path} ({len(ids)} sequences, {len(rows[ids[0]])} columns)")


if __name__ == "__main__":
    main()
