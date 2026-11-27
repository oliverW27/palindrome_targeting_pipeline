# linker_composition

Sequence identity and amino-acid composition of short linker windows in the
transposase, comparing elements listed in the family's `groupings/` file
("grouped") against the remaining elements in the alignment ("non-grouped").

Windows are given in the **reference element's ungapped residue numbering**
(IS1351 for IS3), mapped onto the family alignment, and each element's residues
in those columns are cut out (gaps removed).

## Reproduce

```bash
cd linker_composition
python linker_composition.py \
    --alignment ../inputs/alignments/selected_IS3_tpases_aligned.fasta \
    --groupings ../groupings/IS3_groupings.txt \
    --reference IS1351 --family IS3 \
    --window 47-70 --window 180-205
```

Requires biopython, scipy, statsmodels and `mafft` (v7, L-INS-i is deterministic)
on PATH. Run 2026-10-23 with Biopython 1.88.

## Outputs — `outputs/{family}_{start}_{end}/`

| File | Contents |
|---|---|
| `groups.txt` | which elements were treated as grouped / non-grouped |
| `region_seqs.fasta` | the cut-out window per element (ungapped) |
| `region_aln.fasta` | those segments realigned with MAFFT L-INS-i |
| `identity.tsv` | per element: segment length, best-matching other element, identical/aligned positions, % identity, % identity vs reference |
| `composition_per_element.tsv` | % of each amino acid and residue class per element |
| `enrichment_aa.tsv` | per amino acid: mean % grouped vs non-grouped, two-sided Mann-Whitney U p, BH-FDR q (across 20 aa), two-sided pooled Fisher p |
| `per_element_baseline.tsv` | **one row per element**: for each class, % in the window, % in that element's own full-length transposase, delta (window − own), and one-sided Fisher p (window vs rest of that protein) |
| `per_element_baseline_summary.tsv` | per class: mean delta and one-sided Wilcoxon signed-rank p (delta vs 0) within grouped and within non-grouped; one-sided MWU p comparing deltas grouped vs non-grouped |
| `enrichment_classes.tsv` | residue classes, **one-sided** tests in the hypothesised direction (polar/charged enriched, hydrophobic depleted in grouped) |

## Definitions

- **% identity** = identical residues / columns where both sequences have a
  residue (gap columns excluded). Best match = highest % identity, ties broken by
  number of identical residues. Short overlaps can inflate this — check `aligned`.
- **Residue classes**: charged DEKR; basic KR; acidic DE; polar uncharged STNQ;
  polar+charged STNQDEKRH; hydrophobic AILMFVW. G, P, C, Y not assigned to a class.
- **Mann-Whitney U** compares per-element fractions (each element weighted equally);
  **Fisher exact** compares pooled residue counts (longer segments weigh more).

## Caveats

- `enrichment_*.tsv` are **relative** (grouped vs non-grouped in the same window);
  use `per_element_baseline*.tsv` to see whether each element is depleted/enriched
  relative to its own protein. With n = 5, the smallest possible one-sided Wilcoxon p is 0.031.
- n = 9 grouped vs 5 non-grouped for IS3; treat p-values as exploratory.
- IS407 is in the alignment but not in `groupings/IS3_groupings.txt` (nor
  `inputs/enrichment/IS3_enrichment.txt`), so it is counted as non-grouped.
