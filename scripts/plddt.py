"""Per-residue pLDDT (AF3 model_0) along the IS3 alignment, PT vs NPT, with per-column tests.

Each alignment column is tested with a two-sided Mann-Whitney U (>= 3 elements per group),
BH-FDR corrected over all columns. Gap columns take the mean pLDDT of the residues either
side of the gap, unless fewer than MIN_FLANK residues lie on one side (terminal gaps).
"""
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

from common import ALIGNMENT, OUTPUTS, read_fasta, residue_plddt

PLOTS = [("whole", None, 169), ("cols_89_150", (89, 150), None)]
MIN_FLANK = 10
DISORDERED = 50
ALPHA = 0.05
COLORS = {"PT": "tab:blue", "NPT": "tab:red"}
SHADE = {"PT": "purple", "NPT": "deepskyblue", "both": "grey"}
OUT_DIR = OUTPUTS / "plddt"
warnings.filterwarnings("ignore", "Mean of empty slice|Degrees of freedom", RuntimeWarning)


def column_plddt(aligned, plddt):
    vals, prev = [], 0
    for c in aligned:
        if c != "-":
            prev += 1
            vals.append(plddt[prev - 1])
        elif MIN_FLANK <= prev <= len(plddt) - MIN_FLANK:
            vals.append((plddt[prev - 1] + plddt[prev]) / 2)
        else:
            vals.append(np.nan)
    return vals


def column_tests(pt, npt):
    p = np.full(pt.shape[1], np.nan)
    for i in range(len(p)):
        a, b = pt[:, i][~np.isnan(pt[:, i])], npt[:, i][~np.isnan(npt[:, i])]
        if len(a) >= 3 and len(b) >= 3:
            p[i] = mannwhitneyu(a, b, alternative="two-sided").pvalue
    q = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    q[ok] = multipletests(p[ok], method="fdr_bh")[1]
    return q


def group_mean(traces):
    mean, std = np.nanmean(traces, axis=0), np.nanstd(traces, axis=0)
    few = np.sum(~np.isnan(traces), axis=0) < 3
    mean[few], std[few] = np.nan, np.nan
    return mean, std


def shade_color(i, mean):
    low = {g for g in mean if mean[g][i] < DISORDERED}
    if low:
        return SHADE["both" if len(low) == 2 else low.pop()]
    return "green" if mean["NPT"][i] > mean["PT"][i] else "orange"


def plot(tag, cols, wrap, records, traces, mean, std, q, n_cols):
    lo, hi = cols or (1, n_cols)
    row_len = wrap or hi - lo + 1
    n_rows = -(-(hi - lo + 1) // row_len)
    plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
                         "xtick.labelsize": 8, "ytick.labelsize": 8})
    fig, axs = plt.subplots(n_rows, 1, squeeze=False, figsize=(7.0, n_rows * 2.0 + 1.1))
    axs = axs[:, 0]
    x = np.arange(1, n_cols + 1)
    sig = [i for i in range(lo - 1, hi) if q[i] < ALPHA]
    kinds = {shade_color(i, mean) for i in sig}

    for r, ax in enumerate(axs):
        start = lo + r * row_len
        for name, group, _ in records:
            ax.plot(x, traces[name], marker="o", markersize=1, linewidth=0.5, alpha=0.3, color=COLORS[group])
        for g in COLORS:
            ax.plot(x, mean[g], linewidth=1.6, color=COLORS[g])
            ax.fill_between(x, mean[g] - std[g], mean[g] + std[g], alpha=0.15, color=COLORS[g])
        for i in sig:
            ax.axvspan(x[i] - 0.5, x[i] + 0.5, alpha=0.2, color=shade_color(i, mean), zorder=0)
        ax.axhline(70, color="grey", linestyle="--", linewidth=0.8)
        ax.axhline(50, color="lightgrey", linestyle="--", linewidth=0.8)
        ax.set_xlim(start - 0.5, start + row_len - 0.5)
        ax.set_ylim(0, 100)
        ax.set_yticks([0, 50, 70, 100])
        ax.set_ylabel("pLDDT")

    axs[-1].set_xlabel("Alignment column")
    axs[0].set_title(f"Per-residue pLDDT: IS3, alignment columns {lo}-{hi}")

    n = {g: sum(1 for _, grp, _ in records if grp == g) for g in COLORS}
    handles = [Line2D([], [], color=COLORS[g], lw=0.6, alpha=0.5, marker="o", ms=2,
                      label=f"{g} elements (n={n[g]})") for g in COLORS]
    handles += [Line2D([], [], color=COLORS[g], lw=1.6, label=f"{g} mean") for g in COLORS]
    if sig:
        handles += [Patch(facecolor="green", alpha=0.4, label="Significant: NPT more ordered"),
                    Patch(facecolor="orange", alpha=0.4, label="Significant: PT more ordered")]
        for kind, who in (("purple", "PT"), ("deepskyblue", "NPT"), ("grey", "both groups")):
            if kind in kinds:
                handles.append(Patch(facecolor=kind, alpha=0.4,
                                     label=f"Significant: {who} disordered (mean pLDDT<{DISORDERED})"))
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=3, fontsize=8,
               frameon=False, handlelength=1.6, columnspacing=1.2, borderaxespad=0.2)
    legend_in = 0.19 * -(-len(handles) // 3) + 0.1
    plt.tight_layout(rect=(0, legend_in / fig.get_figheight(), 1, 1), h_pad=0.6)
    out = OUT_DIR / f"plddt_{tag}.png"
    plt.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {out}: {len(sig)} significant columns")


records = read_fasta(ALIGNMENT)
traces = {name: np.array(column_plddt(seq, residue_plddt(name))) for name, _, seq in records}
by_group = {g: np.array([traces[n] for n, grp, _ in records if grp == g]) for g in COLORS}
stats = {g: group_mean(by_group[g]) for g in COLORS}
mean = {g: stats[g][0] for g in COLORS}
std = {g: stats[g][1] for g in COLORS}
q = column_tests(by_group["PT"], by_group["NPT"])

OUT_DIR.mkdir(parents=True, exist_ok=True)
for tag, cols, wrap in PLOTS:
    plot(tag, cols, wrap, records, traces, mean, std, q, len(records[0][2]))
