#!/usr/bin/env bash
# Regenerate the full-length trees for IS3 and IS30 (each family separately):
#   - sequence-based maximum-likelihood trees (family_ml_tree.py, IQ-TREE)
#   - structure-based TM-score dendrograms (family_dendrogram_structural.py)
# See ALIGNMENT_README.md for details.
#
# Usage:
#   ./run_dendrograms.sh
#
# Requires (all already set up in this repo as of 2026; re-check if moved):
#   - IQ-TREE ($IQTREE_BIN, iqtree3 on PATH, or ~/anaconda3/envs/iqtree/bin/iqtree3)
#   - TMalign binary at bin/TMalign (override with --tmalign on the python script)
#   - AlphaFold model folders under ~/Downloads (fold_<element>_monomer/),
#     used by the structural runs
#
# Input alignments are the per-family MAFFT alignments in inputs/alignments/
# (built by build_family_alignment.py); this script does not rebuild them.

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

ALN_DIR="inputs/alignments"

for FAM in IS30 IS3; do
    echo "== ML tree (IQ-TREE): $FAM =="
    python3 family_ml_tree.py --family "$FAM" \
        --alignment "$ALN_DIR/selected_${FAM}_tpases_aligned.fasta"

    echo "== Structural dendrogram (TM-align): $FAM =="
    python3 family_dendrogram_structural.py --family "$FAM"
done

echo "== Done. See outputs/plddt_graphs/{IS3,IS30}/ and outputs/iqtree/{IS3,IS30}/ =="
