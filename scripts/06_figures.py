#!/usr/bin/env python3
"""Step 6: manuscript figures (PNG, 400 dpi, 7.2 in wide) into figures/."""
import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from common import AA, classic_matrix, read_ncbi_matrix

plt.rcParams.update({
    "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlelocation": "left", "savefig.dpi": 400, "savefig.bbox": "tight", "legend.frameon": False,
})
FOCAL, GREY = "#1f5fbf", "#7a7a7a"


def letter(ax, s):
    ax.text(-0.18, 1.02, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")


def fig1(res, out):
    V = pd.read_csv(os.path.join(res, "validation_by_matrix.csv"))
    mk = {"Classic": "s", "Pfam-BLOSUM": "o", "Capped Pfam-BLOSUM": "D", "Identity window": "^"}
    lab = {"PBC40": "CAPSUM40", "BLOSUM62": "BLOSUM62", "BLOSUM45": "BLOSUM45",
           "BLOSUM50": "BLOSUM50", "PAM250": "PAM250", "VTML80": "VTML80"}
    off = {"fam_s1": {"PBC40": (7, 0, "left"), "BLOSUM62": (7, 0, "left"), "BLOSUM45": (-2, -10, "center"),
                      "BLOSUM50": (7, 0, "left"), "PAM250": (7, 0, "left"), "VTML80": (-7, 0, "right")}}
    leader = {"BLOSUM45": (0.17, 3.92), "PAM250": (0.17, 3.15), "BLOSUM50": (0.50, 3.10), "BLOSUM62": (0.78, 3.62)}
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.1))
    for ax, col, title, L in zip(axes, ["fam_s1", "clan_s5"],
                                 ["Same family (to 1st false hit)", "Other family, same clan (to 5th false hit)"], "ab"):
        for f, g in V.groupby("scheme"):
            g = g[g.matrix != "PBC40"]
            ax.scatter(g.H_bits, 100 * g[col], marker=mk[f], s=22, facecolor="#9a9a9a" if f != "Classic" else "white",
                       edgecolor="#555555", lw=0.8, label=f, zorder=2)
        c = V[V.matrix == "PBC40"].iloc[0]
        ax.scatter(c.H_bits, 100 * c[col], marker="D", s=40, color=FOCAL, zorder=3)
        for _, r in V[V.matrix.isin(lab)].iterrows():
            colr = FOCAL if r.matrix == "PBC40" else "#333333"
            if col == "clan_s5" and r.matrix in leader:
                ax.annotate(lab[r.matrix], (r.H_bits, 100 * r[col]), xytext=leader[r.matrix], fontsize=7, color=colr,
                            va="center", arrowprops=dict(arrowstyle="-", lw=0.5, color="#888888", shrinkA=1, shrinkB=3))
            else:
                dx, dy, ha = off["fam_s1"][r.matrix]
                ax.annotate(lab[r.matrix], (r.H_bits, 100 * r[col]), xytext=(dx, dy), textcoords="offset points",
                            ha=ha, va="center", fontsize=7, color=colr)
        ax.set_xlabel("Relative entropy (bits per pair)"); ax.set_ylabel("Sensitivity (%)")
        ax.set_title(title); ax.margins(0.1); letter(ax, L)
    axes[1].set_xlim(0.1, 1.45)
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(rect=(0, 0.08, 1, 1), w_pad=1.5)
    fig.savefig(os.path.join(out, "fig1_entropy_validation.png")); plt.close(fig)


def fig2(res, out):
    rel = pd.read_csv(os.path.join(res, "paired_change_vs_blosum62.csv"))
    order = ["PBC40", "PB50", "PB45", "W15-30", "BLOSUM50", "BLOSUM45", "PAM250", "VTML80"]
    names = {"PBC40": "CAPSUM40 (proposed)", "PB50": "Pfam-BLOSUM50", "PB45": "Pfam-BLOSUM45",
             "W15-30": "Window 15\u201330%", "BLOSUM45": "BLOSUM45", "BLOSUM50": "BLOSUM50",
             "PAM250": "PAM250", "VTML80": "VTML80"}
    y = np.arange(len(order))[::-1]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0), sharey=True)
    titles = {"fam_s1": "Same family (to 1st false hit)", "clan_s5": "Other family, same clan (to 5th false hit)"}
    for ax, col, L in zip(axes, ["fam_s1", "clan_s5"], "ab"):
        r = rel[rel.metric == col].set_index("matrix").loc[order]
        for yi, nm in zip(y, order):
            c = FOCAL if nm == "PBC40" else GREY
            ax.errorbar(r.loc[nm, "pct"], yi, xerr=[[r.loc[nm, "pct"] - r.loc[nm, "lo"]], [r.loc[nm, "hi"] - r.loc[nm, "pct"]]],
                        fmt="o", color=c, ms=5 if nm == "PBC40" else 4, elinewidth=1.4 if nm == "PBC40" else 1, capsize=0)
        ax.axvline(0, color="#444444", lw=0.8, ls="--")
        ax.set_title(titles[col]); ax.set_xlabel("Change in sensitivity vs BLOSUM62 (%)")
        ax.margins(x=0.08, y=0.06); letter(ax, L)
    axes[0].set_yticks(y); axes[0].set_yticklabels([names[n] for n in order])
    axes[0].get_yticklabels()[0].set_color(FOCAL)
    axes[1].text(0.98, 0.04, "\u2192 higher = better", transform=axes[1].transAxes, ha="right", fontsize=8, color="#6b6b6b")
    fig.tight_layout(w_pad=1.0)
    fig.savefig(os.path.join(out, "fig2_test_paired_change.png")); plt.close(fig)


def fig3(mat_dir, out):
    S = read_ncbi_matrix(os.path.join(mat_dir, "CAPSUM40.txt"))
    D = S - classic_matrix("BLOSUM62")
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.9))
    for ax, M, vmax, title, L, cbl in [(axes[0], S, 9, "CAPSUM40 scores (half-bits)", "a", "Score"),
                                        (axes[1], D, 2, "CAPSUM40 minus BLOSUM62", "b", "Difference")]:
        im = ax.imshow(M, cmap="RdBu_r", vmin=-vmax, vmax=vmax)
        for i in range(20):
            for j in range(20):
                v = int(M[i, j])
                ax.text(j, i, str(v), ha="center", va="center", fontsize=5.5,
                        color="white" if abs(v) >= 0.75 * vmax else "#222222")
        ax.set_xticks(range(20)); ax.set_xticklabels(list(AA)); ax.set_yticks(range(20)); ax.set_yticklabels(list(AA))
        ax.tick_params(length=0)
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_title(title); ax.text(-0.1, 1.02, L, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
        cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, ticks=[-vmax, 0, vmax])
        cb.set_label(cbl); cb.outline.set_visible(False)
    fig.tight_layout(w_pad=1.0)
    fig.savefig(os.path.join(out, "fig3_capsum40_matrix.png")); plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", default="results")
    ap.add_argument("--matrices", default="matrices")
    ap.add_argument("--out", default="figures")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    fig1(a.results, a.out); fig2(a.results, a.out); fig3(a.matrices, a.out)
    print("figures written to", a.out)


if __name__ == "__main__":
    main()
