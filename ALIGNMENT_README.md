# Family trees: sequence ML tree vs structural dendrogram

Two scripts generate full-length trees for the IS3 and IS30 transposase
families (each family on its own), with leaves coloured by Group A vs Group B
(see `groupings/`). Neither depends on `plddt_disorder.py`.

| Script | Basis | Needs |
|---|---|---|
| `family_ml_tree.py` | Maximum-likelihood tree (IQ-TREE) from the MAFFT alignment | Alignment FASTA + IQ-TREE |
| `family_dendrogram_structural.py` | UPGMA on 1 − TM-score (pairwise TM-align of AlphaFold models) | AlphaFold model folders + the TMalign binary |

`family_ml_tree.py` replaced `family_dendrogram.py` (mismatch ratio + UPGMA)
for the sequence-based trees. The old script is still here but is no longer
run. The ML setup follows
`../tpase_3d_alignments/tpase_alignment_data/IS630_workflow/1_sequence_alignment/align_and_cluster_IS630.py`.

Current element sets (from `inputs/alignments/`):
- **IS3**: 14 elements (`selected_IS3_tpases_aligned.fasta`)
- **IS30**: 6 elements (`selected_IS30_tpases_aligned.fasta`)

These alignments are made by `build_family_alignment.py` (MAFFT `--auto`) from
`inputs/selected/SELECTED_{IS3,IS30}.txt`. To change the element set, edit the
selection file, rebuild the alignment with `--force`, then rerun the trees.

## Quick start

```bash
./run_dendrograms.sh
```

Outputs:

```
outputs/plddt_graphs/{IS3,IS30}/ml_tree_{family}_full_length.png               # sequence, ML
outputs/plddt_graphs/{IS3,IS30}/dendrogram_{family}_full_length_structural.png  # structural
outputs/iqtree/{IS3,IS30}/{family}_ml.*   # IQ-TREE files: .treefile (ML tree + UFBoot),
                                          # .iqtree (report incl. selected model)
```

## ML tree details (`family_ml_tree.py`)

- IQ-TREE 3 settings: `-st AA -m MFP -B 1000 -seed 12345 -T 1`. ModelFinder
  picks the model by BIC, there are 1000 ultrafast bootstraps, and the fixed
  seed and single thread make reruns reproducible.
- Binary lookup: `$IQTREE_BIN`, then `iqtree3`/`iqtree2`/`iqtree` on `$PATH`,
  then `~/anaconda3/envs/iqtree/bin/iqtree3`.
- The ML tree is **unrooted**. The figure is midpoint-rooted for display only
  (or rooted on `--outgroup NAME [NAME ...]` if given). UFBoot support is
  re-attached per split after rooting so values stay on the correct branches.
  Each value is placed next to its node in the first spot that doesn't touch
  any branch, leaf label or the legend. If none fits, the script prints a
  warning.
- Selected models (BIC, current alignments): **LG+G4** for both IS3 (14 seqs,
  500 sites, α = 1.80) and IS30 (6 seqs, 450 sites, α = 1.26). See
  `outputs/iqtree/{family}/{family}_ml.iqtree`.
- Leaf labels are coloured by group only (Group A blue, Group B red). The legend shows just these two.
- With 6 sequences the IS30 tree has very few internal splits. Treat its
  bootstrap values with care.

Single family:

```bash
python3 family_ml_tree.py --family IS30 \
    --alignment inputs/alignments/selected_IS30_tpases_aligned.fasta
```

## Structural dendrogram (`family_dendrogram_structural.py`)

Needs AlphaFold models under `~/Downloads/fold_<element>_monomer/` (it uses the
highest-pTM model) and `bin/TMalign`. Elements without a model are skipped
with a printed message.

```bash
python3 family_dendrogram_structural.py --family IS30
```

## Groupings

`groupings/{family}_groupings.txt` has one Group-A element id per line. Every
other element in the family is Group B. The scripts stop with an error if the
file is missing.
