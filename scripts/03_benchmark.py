#!/usr/bin/env python3
"""Step 3: remote homology benchmark on held-out Pfam clans (Methods 2.5-2.6).

  --set val   every matrix x 12 gap settings  -> results/validation_grid.csv
  --set test  matrices at their selected gaps -> results/test_results.csv
                                                 results/test_per_query.csv

Every query is aligned to every database sequence by full Smith-Waterman
(parasail, striped saturating SIMD). Hits are ranked by lambda*S - ln(target length).
Family tier: same family = true positive. Clan tier: other family, same clan = true
positive (same-family hits ignored). Other clans = false positives in both tiers.

Runtime with 2 processes: validation grid ~20 min, test ~5 min.
"""
import argparse
import os
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd
import parasail

sys.path.insert(0, os.path.dirname(__file__))
from common import AA, THIRD_BIT, benchmark_sets, lam
import importlib
bm = importlib.import_module("02_build_matrices")

DB = Q = PBG = None


def pmat(S):
    m = parasail.matrix_create(AA, 0, 0)
    for i in range(20):
        for j in range(20):
            m.set_value(i, j, int(S[i, j]))
    return m


def evaluate(args):
    name, S, go, ge = args
    m = pmat(S)
    l = lam(S, PBG)
    seqs = DB.seq.tolist()
    fam, clan = DB.fam.values, DB.clan.values
    loglen = np.log(DB.seq.str.len().values)
    out = {t: {"s1": [], "s5": [], "P": []} for t in ("fam", "clan")}
    perq = []
    for qi in Q:
        prof = parasail.profile_create_sat(seqs[qi], m)
        sc = np.array([parasail.sw_striped_profile_sat(prof, s, go, ge).score for s in seqs], float)
        key = l * sc - loglen
        notself = np.ones(len(seqs), bool); notself[qi] = False
        fp = clan != clan[qi]
        tiers = {"fam": (fam == fam[qi]) & notself, "clan": (clan == clan[qi]) & (fam != fam[qi])}
        row = {"matrix": name, "query": DB.name.iat[qi]}
        for tn, tp in tiers.items():
            keep = tp | fp
            k, t = key[keep], tp[keep]
            nT = t.sum()
            if nT == 0:
                continue
            ts = t[np.argsort(-k, kind="stable")]
            cf = np.cumsum(~ts)
            a1, a5 = ts[cf < 1].sum() / nT, ts[cf < 5].sum() / nT
            out[tn]["s1"].append(a1); out[tn]["s5"].append(a5); out[tn]["P"].append(np.c_[k, t])
            row[f"{tn}_s1"], row[f"{tn}_s5"] = a1, a5
        perq.append(row)
    res = {"matrix": name, "go": go, "ge": ge}
    for tn in out:
        P = np.vstack(out[tn]["P"]); P = P[np.argsort(-P[:, 0])]
        T = P[:, 1].astype(bool); nF = (~T).sum(); cf = np.cumsum(~T)
        res[f"{tn}_s1"] = np.mean(out[tn]["s1"]); res[f"{tn}_s5"] = np.mean(out[tn]["s5"])
        res[f"{tn}_p001"] = T[cf <= 0.001 * nF].sum() / T.sum()
        res[f"{tn}_p01"] = T[cf <= 0.01 * nF].sum() / T.sum()
        res[f"{tn}_nq"] = len(out[tn]["s1"])
    return res, perq


def main():
    global DB, Q, PBG
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--set", choices=["val", "test"], required=True)
    ap.add_argument("--work", default="work")
    ap.add_argument("--vtml80", default="matrices/reference/VTML80.out")
    ap.add_argument("--results", default="results")
    ap.add_argument("--matrices", nargs="*", help="restrict to these matrix names")
    ap.add_argument("--nproc", type=int, default=2)
    a = ap.parse_args()
    os.makedirs(a.results, exist_ok=True)

    mats, scheme, PBG = bm.all_matrices(a.work, a.vtml80)
    (val_db, val_q), (test_db, test_q) = benchmark_sets(os.path.join(a.work, "bench_seqs.csv"))
    DB, Q = (val_db, val_q) if a.set == "val" else (test_db, test_q)
    print(f"{a.set}: {len(DB)} sequences, {DB.fam.nunique()} families, {DB.clan.nunique()} clans, {len(Q)} queries")

    jobs = []
    if a.set == "val":
        names = a.matrices or [n for n in mats if n not in ("W35-50", "W40-60", "W50-70", "PB80")]
        for nm in names:
            f = 1.5 if nm in THIRD_BIT else 1.0
            for go in [8, 9, 10, 11, 12, 13]:
                for ge in [1, 2]:
                    jobs.append((nm, mats[nm], int(round(go * f)), int(round(ge * f))))
    else:
        sel = pd.read_csv(os.path.join(a.results, "selected_gaps.csv")).set_index("matrix")
        names = a.matrices or ["PBC40", "W15-30", "PB45", "PB50", "BLOSUM62", "BLOSUM45",
                               "BLOSUM50", "PAM250", "VTML80"]
        for nm in names:
            jobs.append((nm, mats[nm], int(sel.loc[nm, "go"]), int(sel.loc[nm, "ge"])))
        if "BLOSUM62" in names:
            jobs.append(("BLOSUM62_11/1", mats["BLOSUM62"], 11, 1))

    with Pool(a.nproc) as pool:
        out = pool.map(evaluate, jobs, chunksize=1)
    res = pd.DataFrame([r for r, _ in out]).assign(set=a.set)
    if a.set == "val":
        res.to_csv(os.path.join(a.results, "validation_grid.csv"), index=False)
    else:
        res.to_csv(os.path.join(a.results, "test_results.csv"), index=False)
        pd.DataFrame([row for _, pq in out for row in pq]).to_csv(
            os.path.join(a.results, "test_per_query.csv"), index=False)
    print(res.drop(columns="set").round(4).to_string(index=False))


if __name__ == "__main__":
    main()
