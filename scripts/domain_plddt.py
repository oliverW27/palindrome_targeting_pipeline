"""Mean pLDDT inside the AF-domain-annotation domains vs over the whole protein, per element.

Uses the tool's own parsing, so domains and pLDDT are exactly those in its graphs.
Usage: python scripts/domain_plddt.py AF-domain-annotation_DIR MODELS_DIR
"""
import importlib.util
import sys

import numpy as np
from scipy.stats import mannwhitneyu, wilcoxon

from common import INPUTS, OUTPUTS, groups

spec = importlib.util.spec_from_file_location("tool", f"{sys.argv[1]}/plot_af3_domains.py")
tool = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tool)
domains = {protein: doms for protein, doms, _, _ in tool.read_interproscan([str(INPUTS / "interproscan.tsv")]).values()}

rows = []
lines = ["element\tgroup\tdomain_residues\tlength\tdomain_plddt\tprotein_plddt\tdifference"]
for name, group in groups().items():
    _, chains = tool.read_model(f"{sys.argv[2]}/{name}/fold_{name}_full_data_0.json")
    plddt = np.array(chains[0][2])
    mask = np.zeros(len(plddt), bool)
    for d in domains[name]:
        mask[d.start - 1:d.end] = True
    dom, whole = plddt[mask].mean(), plddt.mean()
    rows.append((group, dom, whole))
    lines.append(f"{name}\t{group}\t{mask.sum()}\t{len(plddt)}\t{dom:.1f}\t{whole:.1f}\t{dom - whole:.1f}")

lines += ["", "test\tp"]
for label, sub in (("all", rows), ("PT", [r for r in rows if r[0] == "PT"]), ("NPT", [r for r in rows if r[0] == "NPT"])):
    p = wilcoxon([r[1] for r in sub], [r[2] for r in sub]).pvalue
    lines.append(f"Wilcoxon domain vs protein, {label} (n={len(sub)})\t{p:.3g}")
diff = {g: [r[1] - r[2] for r in rows if r[0] == g] for g in ("PT", "NPT")}
lines.append(f"Mann-Whitney PT vs NPT, difference\t{mannwhitneyu(diff['PT'], diff['NPT']).pvalue:.3g}")

text = "\n".join(lines) + "\n"
(OUTPUTS / "domain_plddt.tsv").write_text(text)
print(text)
