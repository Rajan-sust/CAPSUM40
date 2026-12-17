#!/usr/bin/env python3
"""Step 5: paired bootstrap of per-query test differences (Methods 2.7).

Writes results/paired_bootstrap.csv (CAPSUM40 minus comparator, absolute)
and results/paired_change_vs_blosum62.csv (each matrix vs BLOSUM62, % of BLOSUM62 mean).
Bootstrap intervals are random resamples; the seeds below reproduce the published values.
"""
import argparse
import os

import numpy as np
import pandas as pd


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", default="results")
    ap.add_argument("--target", default="PBC40")
    a = ap.parse_args()
    pq = pd.read_csv(os.path.join(a.results, "test_per_query.csv"))
    per = {m: g.set_index("query") for m, g in pq.groupby("matrix")}

    rb = np.random.default_rng(5)
    out = []
    for b in ["BLOSUM62", "BLOSUM62_11/1", "BLOSUM50", "BLOSUM45", "PB45", "PB50", "W15-30"]:
        for col in ["fam_s1", "fam_s5", "clan_s1", "clan_s5"]:
            d = (per[a.target][col] - per[b][col]).dropna().values
            bm = d[rb.integers(0, len(d), (5000, len(d)))].mean(1)
            out.append((b, col, d.mean(), np.percentile(bm, 2.5), np.percentile(bm, 97.5)))
    pd.DataFrame(out, columns=["vs", "metric", "diff", "ci_lo", "ci_hi"]).to_csv(
        os.path.join(a.results, "paired_bootstrap.csv"), index=False)

    rb2 = np.random.default_rng(9)
    # per-matrix means with 95% intervals (drawn first, as in the published run)
    summ = []
    for nm in ["PBC40", "PB50", "PB45", "W15-30", "BLOSUM45", "BLOSUM50", "BLOSUM62", "PAM250", "VTML80"]:
        for col in ["fam_s1", "clan_s5"]:
            d = per[nm][col].dropna().values
            bm = d[rb2.integers(0, len(d), (4000, len(d)))].mean(1)
            summ.append((nm, col, d.mean(), np.percentile(bm, 2.5), np.percentile(bm, 97.5)))
    pd.DataFrame(summ, columns=["matrix", "metric", "mean", "lo", "hi"]).to_csv(
        os.path.join(a.results, "test_summary_ci.csv"), index=False)
    rows = []
    for nm in ["PBC40", "PB50", "PB45", "W15-30", "BLOSUM50", "BLOSUM45", "PAM250", "VTML80"]:
        for col in ["fam_s1", "clan_s5"]:
            base = per["BLOSUM62"][col]
            d = (per[nm][col] - base).dropna().values
            bm = d[rb2.integers(0, len(d), (4000, len(d)))].mean(1)
            rows.append((nm, col, 100 * d.mean() / base.mean(),
                         100 * np.percentile(bm, 2.5) / base.mean(), 100 * np.percentile(bm, 97.5) / base.mean()))
    rel = pd.DataFrame(rows, columns=["matrix", "metric", "pct", "lo", "hi"])
    rel.to_csv(os.path.join(a.results, "paired_change_vs_blosum62.csv"), index=False)
    print(pd.read_csv(os.path.join(a.results, "paired_bootstrap.csv")).round(4).to_string(index=False))
    print(rel.round(2).to_string(index=False))


if __name__ == "__main__":
    main()
