#!/usr/bin/env bash
# PAE and pLDDT graphs with InterProScan domains (github.com/oliverW27/AF-domain-annotation),
# then mean pLDDT inside domains vs over the whole protein.
set -euo pipefail
cd "$(dirname "$0")/.."

tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
git clone -q https://github.com/oliverW27/AF-domain-annotation "$tmp/tool"
git -C "$tmp/tool" checkout -q 6d9944e

for dir in inputs/af3/*/; do
    name=$(basename "$dir")
    mkdir -p "$tmp/models/$name"
    ln -s "$PWD/$dir/full_data_0.json" "$tmp/models/$name/fold_${name}_full_data_0.json"
    ln -s "$PWD/$dir/model_0.cif" "$tmp/models/$name/fold_${name}_model_0.cif"
done

rm -rf "$tmp/tool/graphs" outputs/af3_domains
python "$tmp/tool/plot_af3_domains.py" --json-dir "$tmp/models" --tsv inputs/interproscan.tsv
mv "$tmp/tool/graphs" outputs/af3_domains
python scripts/domain_plddt.py "$tmp/tool" "$tmp/models"
