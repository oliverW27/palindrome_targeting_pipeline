#!/usr/bin/env python3
"""
Sequence identity and amino-acid composition of transposase linker windows.

For each window (given in the REFERENCE element's ungapped residue numbering):
  1. Map the window onto columns of the family alignment and cut out each
     element's residues (gaps removed).
  2. Realign the cut segments with MAFFT L-INS-i.
  3. Pairwise % identity: for each element, its best-matching other element.
     %id = identical residues / columns where both sequences have a residue.
  4. Composition: compare grouped elements (listed in --groupings) vs the rest.
     - Per amino acid: two-sided Mann-Whitney U on per-element fractions,
       BH-FDR corrected across the 20 amino acids; plus pooled Fisher exact.
     - Residue classes (see CLASSES): one-sided tests in the hypothesised
       direction (polar/charged enriched, hydrophobic depleted in grouped).
  5. Per-element baseline: each element's window vs its own full-length
     transposase (Fisher: window vs rest of protein); deltas summarised per
     set (Wilcoxon signed-rank vs 0) and compared between sets (MWU).

Usage:
    python linker_composition.py \
        --alignment ../inputs/alignments/selected_IS3_tpases_aligned.fasta \
        --groupings ../groupings/IS3_groupings.txt \
        --reference IS1351 --family IS3 \
        --window 47-70 --window 180-205

Outputs go to outputs/{family}_{start}_{end}/ (see README.md).
Requires: biopython, scipy, statsmodels, mafft on PATH.
"""
import argparse
import subprocess
from pathlib import Path

from Bio import SeqIO
from scipy.stats import fisher_exact, mannwhitneyu, wilcoxon
from statsmodels.stats.multitest import multipletests

AAS = "ACDEFGHIKLMNPQRSTVWY"
# name -> (residues, hypothesised direction in grouped vs non-grouped)
CLASSES = {
    "charged (DEKR)": ("DEKR", "greater"),
    "basic (KR)": ("KR", "greater"),
    "acidic (DE)": ("DE", "greater"),
    "polar uncharged (STNQ)": ("STNQ", "greater"),
    "polar+charged (STNQDEKRH)": ("STNQDEKRH", "greater"),
    "hydrophobic (AILMFVW)": ("AILMFVW", "less"),
}


def strip_suffix(name):
    return name.split()[0].replace("_transposase", "")


def extract_window(aln, reference, start, end):
    ref = aln[reference]
    cols, pos = {}, 0
    for i, c in enumerate(ref):
        if c != "-":
            pos += 1
            cols[pos] = i
    c0, c1 = cols[start], cols[end]
    return {k: v[c0:c1 + 1].replace("-", "") for k, v in aln.items()}


def pid(x, y):
    both = [(p, q) for p, q in zip(x, y) if p != "-" and q != "-"]
    return sum(p == q for p, q in both), len(both)


def frac(seq, residues):
    return sum(seq.count(r) for r in residues) / len(seq)


def pooled_counts(seqs, residues):
    hits = sum(sum(s.count(r) for r in residues) for s in seqs)
    total = sum(len(s) for s in seqs)
    return hits, total - hits


def compare(grp, non, residues, alternative):
    g = [frac(s, residues) for s in grp]
    n = [frac(s, residues) for s in non]
    p_mwu = mannwhitneyu(g, n, alternative=alternative).pvalue
    fisher_alt = {"two-sided": "two-sided", "greater": "greater", "less": "less"}[alternative]
    p_fisher = fisher_exact([pooled_counts(grp, residues), pooled_counts(non, residues)],
                            alternative=fisher_alt).pvalue
    return 100 * sum(g) / len(g), 100 * sum(n) / len(n), p_mwu, p_fisher


def run_window(aln, grouped, args, start, end):
    out = Path(args.outdir) / f"{args.family}_{start}_{end}"
    out.mkdir(parents=True, exist_ok=True)
    segs = extract_window(aln, args.reference, start, end)

    raw = out / "region_seqs.fasta"
    raw.write_text("".join(f">{k}\n{s}\n" for k, s in segs.items()))
    aligned = subprocess.run(["mafft", "--quiet", "--localpair", "--maxiterate", "1000", str(raw)],
                             check=True, capture_output=True, text=True).stdout
    (out / "region_aln.fasta").write_text(aligned)
    seg_aln = {r.id: str(r.seq) for r in SeqIO.parse(out / "region_aln.fasta", "fasta")}

    with open(out / "identity.tsv", "w") as f:
        f.write("element\tlength\tbest_match\tidentical\taligned\tpct_identity\tpct_identity_vs_ref\n")
        for k, s in seg_aln.items():
            best = max(((o, *pid(s, seg_aln[o])) for o in seg_aln if o != k),
                       key=lambda t: (t[1] / t[2], t[1]))
            m, n = pid(s, seg_aln[args.reference])
            vs_ref = "-" if k == args.reference else f"{100 * m / n:.1f}"
            f.write(f"{k}\t{len(segs[k])}\t{best[0]}\t{best[1]}\t{best[2]}\t"
                    f"{100 * best[1] / best[2]:.1f}\t{vs_ref}\n")

    grp = [s for k, s in segs.items() if k.lower() in grouped]
    non = [s for k, s in segs.items() if k.lower() not in grouped]
    with open(out / "groups.txt", "w") as f:
        f.write("grouped\t" + ",".join(k for k in segs if k.lower() in grouped) + "\n")
        f.write("non_grouped\t" + ",".join(k for k in segs if k.lower() not in grouped) + "\n")

    with open(out / "composition_per_element.tsv", "w") as f:
        f.write("element\tgrouped\tlength\t" + "\t".join(AAS) + "\t"
                + "\t".join(CLASSES) + "\n")
        for k, s in segs.items():
            vals = [frac(s, a) for a in AAS] + [frac(s, r) for r, _ in CLASSES.values()]
            f.write(f"{k}\t{k.lower() in grouped}\t{len(s)}\t"
                    + "\t".join(f"{100 * v:.1f}" for v in vals) + "\n")

    aa_rows = [(a, *compare(grp, non, a, "two-sided")) for a in AAS]
    q = multipletests([r[3] for r in aa_rows], method="fdr_bh")[1]
    with open(out / "enrichment_aa.tsv", "w") as f:
        f.write("aa\tgrouped_pct\tnon_grouped_pct\tdiff\tmwu_p_2sided\tbh_q\tfisher_p_2sided\n")
        for r, qq in zip(aa_rows, q):
            f.write(f"{r[0]}\t{r[1]:.1f}\t{r[2]:.1f}\t{r[1] - r[2]:.1f}\t{r[3]:.4f}\t{qq:.3f}\t{r[4]:.4f}\n")

    with open(out / "enrichment_classes.tsv", "w") as f:
        f.write("class\ttest_direction\tgrouped_pct\tnon_grouped_pct\tdiff\tmwu_p_1sided\tfisher_p_1sided\n")
        for name, (res, alt) in CLASSES.items():
            g, n, p, pf = compare(grp, non, res, alt)
            f.write(f"{name}\tgrouped {alt}\t{g:.1f}\t{n:.1f}\t{g - n:.1f}\t{p:.4f}\t{pf:.4f}\n")

    # Per-element baseline: each element's window vs its OWN full-length
    # transposase. Fisher test is window vs the rest of that protein (window
    # residues removed), one-sided in the class's hypothesised direction.
    full = {k: v.replace("-", "") for k, v in aln.items()}
    deltas = {name: {} for name in CLASSES}
    with open(out / "per_element_baseline.tsv", "w") as f:
        cols = []
        for name in CLASSES:
            tag = name.split(" (")[0].replace(" ", "_").replace("+", "_")
            cols += [f"{tag}_window_pct", f"{tag}_own_full_pct", f"{tag}_delta", f"{tag}_fisher_p_1sided"]
        f.write("element\tgrouped\twindow_len\tfull_len\t" + "\t".join(cols) + "\n")
        for k, s in segs.items():
            vals = []
            for name, (res, alt) in CLASSES.items():
                win = pooled_counts([s], res)
                tot = pooled_counts([full[k]], res)
                rest = (tot[0] - win[0], tot[1] - win[1])
                p = fisher_exact([win, rest], alternative=alt).pvalue
                d = 100 * (frac(s, res) - frac(full[k], res))
                deltas[name][k] = d
                vals += [f"{100 * frac(s, res):.1f}", f"{100 * frac(full[k], res):.1f}", f"{d:.1f}", f"{p:.4f}"]
            f.write(f"{k}\t{k.lower() in grouped}\t{len(s)}\t{len(full[k])}\t" + "\t".join(vals) + "\n")

    # Summary of per-element deltas: is each set shifted from its own baseline
    # (Wilcoxon signed-rank vs 0), and do grouped deltas differ from non-grouped (MWU)?
    with open(out / "per_element_baseline_summary.tsv", "w") as f:
        f.write("class\ttest_direction\tgrouped_mean_delta\tgrouped_wilcoxon_p\t"
                "non_grouped_mean_delta\tnon_grouped_wilcoxon_p\tdelta_grouped_vs_non_mwu_p\n")
        for name, (_, alt) in CLASSES.items():
            g = [d for k, d in deltas[name].items() if k.lower() in grouped]
            n = [d for k, d in deltas[name].items() if k.lower() not in grouped]
            f.write(f"{name}\t{alt}\t{sum(g) / len(g):.1f}\t{wilcoxon(g, alternative=alt).pvalue:.4f}\t"
                    f"{sum(n) / len(n):.1f}\t{wilcoxon(n, alternative=alt).pvalue:.4f}\t"
                    f"{mannwhitneyu(g, n, alternative=alt).pvalue:.4f}\n")
    print(f"wrote {out}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--alignment", required=True)
    ap.add_argument("--groupings", required=True, help="one element ID per line (case-insensitive)")
    ap.add_argument("--reference", required=True, help="element whose numbering defines windows")
    ap.add_argument("--family", required=True, help="label used in output folder names")
    ap.add_argument("--window", action="append", required=True, help="START-END, 1-based inclusive")
    ap.add_argument("--outdir", default=str(Path(__file__).parent / "outputs"))
    args = ap.parse_args()

    aln = {strip_suffix(r.description): str(r.seq) for r in SeqIO.parse(args.alignment, "fasta")}
    grouped = {l.strip().lower() for l in open(args.groupings) if l.strip()}
    for w in args.window:
        start, end = map(int, w.split("-"))
        run_window(aln, grouped, args, start, end)


if __name__ == "__main__":
    main()
