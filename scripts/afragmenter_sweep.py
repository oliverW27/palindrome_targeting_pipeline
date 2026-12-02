"""AFragmenter domain count across PAE thresholds 0-30 for each element; PT vs NPT summary."""
import json
import random

import numpy as np
from afragmenter import AFragmenter
from scipy.stats import mannwhitneyu

from common import AF3, OUTPUTS, groups

THRESHOLDS = np.arange(0, 31, 2)
RESOLUTION = 0.7
MIN_SIZE = 20
SEED = 12345


def n_domains(pae, threshold):
    random.seed(SEED)
    result = AFragmenter(pae, threshold=float(threshold)).cluster(resolution=RESOLUTION, min_size=MIN_SIZE)
    return len(result.cluster_intervals)


rows = []
for name, group in groups().items():
    pae = np.asarray(json.load(open(AF3 / name / "full_data_0.json"))["pae"], dtype=float)
    counts = [n_domains(pae, t) for t in THRESHOLDS]
    single = [t for t, n in zip(THRESHOLDS, counts) if n <= 1]
    collapse = single[0] if single else THRESHOLDS[-1]
    rows.append((name, group, np.mean(counts), collapse))

lines = ["element\tgroup\tmean_domains\tcollapse_threshold"]
lines += [f"{n}\t{g}\t{m:.3f}\t{c}" for n, g, m, c in rows]
lines += ["", "metric\tPT_median\tNPT_median\tmannwhitney_p"]
for i, metric in ((2, "mean_domains"), (3, "collapse_threshold")):
    pt = [r[i] for r in rows if r[1] == "PT"]
    npt = [r[i] for r in rows if r[1] == "NPT"]
    p = mannwhitneyu(pt, npt, alternative="two-sided").pvalue
    lines.append(f"{metric}\t{np.median(pt):g}\t{np.median(npt):g}\t{p:.4f}")
text = "\n".join(lines) + "\n"
print(text)
(OUTPUTS / "afragmenter.tsv").write_text(text)
