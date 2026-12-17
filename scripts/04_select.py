#!/usr/bin/env python3
"""Step 4: choose each matrix's gap setting and the best matrix on validation.

For every matrix, the gap setting with the best mean rank over six validation
measures is kept; matrices are then ranked by the same mean rank (Methods 2.6).
Writes results/selected_gaps.csv and results/validation_by_matrix.csv.
"""
import argparse
import os

import pandas as pd

METRICS = ["fam_s1", "fam_s5", "fam_p01", "clan_s5", "clan_p001", "clan_p01"]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", default="results")
    a = ap.parse_args()
    grid = pd.read_csv(os.path.join(a.results, "validation_grid.csv"))
    rows = []
    for _, g in grid.groupby("matrix"):
        r = g[METRICS].rank(ascending=False).mean(axis=1)
        rows.append(g.loc[r.idxmin()])
    sel = pd.DataFrame(rows).reset_index(drop=True)
    sel["mean_rank"] = sel[METRICS].rank(ascending=False).mean(axis=1)
    sel = sel.sort_values("mean_rank")
    props = os.path.join(a.results, "matrix_properties.csv")
    if os.path.exists(props):
        sel = sel.merge(pd.read_csv(props)[["matrix", "scheme", "H_bits", "lambda"]], on="matrix", how="left")
    sel.to_csv(os.path.join(a.results, "validation_by_matrix.csv"), index=False)
    sel[["matrix", "go", "ge"]].to_csv(os.path.join(a.results, "selected_gaps.csv"), index=False)
    print(sel[["matrix", "go", "ge"] + METRICS + ["mean_rank"]].round(4).to_string(index=False))
    print("selected matrix:", sel.iloc[0].matrix)


if __name__ == "__main__":
    main()
