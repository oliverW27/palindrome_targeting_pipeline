"""pTM of AF3 model_0 and MSA depth (NEFFy Neff at 80% identity, divided by sqrt(L)) per element."""
import json

import neffy
import numpy as np
from scipy.stats import mannwhitneyu

from common import AF3, OUTPUTS, groups

rows = []
lines = ["element\tgroup\tpTM\tNeff\tL\tNeff/sqrt(L)"]
for name, group in groups().items():
    ptm = json.load(open(AF3 / name / "summary_confidences_0.json"))["ptm"]
    L, _, neff = neffy.compute_neff(file=str(AF3 / name / "unpaired_msa.a3m"), threshold=0.8,
                                    norm=neffy.Normalization.No_Normalization)
    rows.append((group, ptm, neff, neff / np.sqrt(L)))
    lines.append(f"{name}\t{group}\t{ptm:.2f}\t{neff:.1f}\t{L}\t{neff / np.sqrt(L):.1f}")
    print(lines[-1], flush=True)

lines += ["", "metric\tPT_median\tNPT_median\tmannwhitney_p"]
for i, metric in ((1, "pTM"), (2, "Neff"), (3, "Neff/sqrt(L)")):
    pt = [r[i] for r in rows if r[0] == "PT"]
    npt = [r[i] for r in rows if r[0] == "NPT"]
    p = mannwhitneyu(pt, npt, alternative="two-sided").pvalue
    lines.append(f"{metric}\t{np.median(pt):.2f}\t{np.median(npt):.2f}\t{p:.4f}")
(OUTPUTS / "neff_ptm.tsv").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
