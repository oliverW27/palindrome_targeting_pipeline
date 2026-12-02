#!/usr/bin/env bash
# Run inside the conda env from environment.yml: conda activate palindrome_disorder
set -euo pipefail
cd "$(dirname "$0")"

for step in align tree neff_ptm plddt afragmenter_sweep linker; do
    python "scripts/$step.py"
done
scripts/af3_domains.sh
