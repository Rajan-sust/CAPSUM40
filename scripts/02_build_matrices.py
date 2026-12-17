#!/usr/bin/env python3
"""Step 2: turn substitution counts into log-odds matrices (half-bits).

Writes, for each of the 16 candidate matrices (8 identity windows, 4 Pfam-BLOSUM,
4 capped Pfam-BLOSUM):
  matrices/candidates/<name>.txt   20x20 matrix, NCBI layout
and
  matrices/CAPSUM40.txt            full 24-letter NCBI matrix (B, Z, X, *)
  matrices/CAPSUM40_background_frequencies.csv
  results/matrix_properties.csv    H (bits) and lambda for every matrix, classic ones included
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from common import (AA, CLUST, CLUST_CAPPED, WINDOWS, classic_matrix, lam, logodds,
                    read_ncbi_matrix, rel_entropy_bits, to_half_bits, window_name)


def candidate_matrices(work):
    cw = np.load(os.path.join(work, "counts.npz"))
    cc = np.load(os.path.join(work, "counts_capped.npz"))
    mats, scheme = {}, {}
    for k, (lo, hi) in enumerate(WINDOWS):
        n = window_name(lo, hi)
        mats[n] = to_half_bits(logodds(cw["win"][k])[2]); scheme[n] = "Identity window"
    for k, t in enumerate(CLUST):
        n = f"PB{int(t * 100)}"
        mats[n] = to_half_bits(logodds(cw["cl"][k])[2]); scheme[n] = "Pfam-BLOSUM"
    for k, t in enumerate(CLUST_CAPPED):
        n = f"PBC{int(t * 100)}"
        mats[n] = to_half_bits(logodds(cc["clc"][k])[2]); scheme[n] = "Capped Pfam-BLOSUM"
    pbg = logodds(cw["cl"][2])[1]   # Pfam training background (marginals of PB62 counts)
    return mats, scheme, pbg, cc["clc"][0]


def all_matrices(work, vtml80_path):
    mats, scheme, pbg, _ = candidate_matrices(work)
    for nm in ["BLOSUM45", "BLOSUM50", "BLOSUM62", "PAM250"]:
        mats[nm] = classic_matrix(nm); scheme[nm] = "Classic"
    mats["VTML80"] = read_ncbi_matrix(vtml80_path); scheme["VTML80"] = "Classic"
    return mats, scheme, pbg


def write_20(path, S, header=""):
    with open(path, "w") as f:
        if header:
            f.write(header)
        f.write("   " + "  ".join(f"{c:>2}" for c in AA) + "\n")
        for i, r in enumerate(AA):
            f.write(f"{r} " + " ".join(f"{int(S[i, j]):>3}" for j in range(20)) + "\n")


def write_capsum40(path, cnt):
    q, p, s = logodds(cnt)
    S = to_half_bits(s)
    idx = {a: i for i, a in enumerate(AA)}

    def amb(letters):
        ii = [idx[a] for a in letters]
        qq = q[ii].sum(0); pp = p[ii].sum()
        return (np.rint(2 * np.log2(qq / (pp * p))).astype(int),
                int(np.rint(2 * np.log2(q[np.ix_(ii, ii)].sum() / (pp * pp)))))

    Bv, BB = amb("DN"); Zv, ZZ = amb("EQ")
    dn, eq = [idx["D"], idx["N"]], [idx["E"], idx["Q"]]
    BZ = int(np.rint(2 * np.log2(q[np.ix_(dn, eq)].sum() / (p[dn].sum() * p[eq].sum()))))
    order = list(AA) + ["B", "Z", "X", "*"]
    M = pd.DataFrame(0, index=order, columns=order)
    M.loc[list(AA), list(AA)] = S
    M.loc["B", list(AA)] = Bv; M.loc[list(AA), "B"] = Bv
    M.loc["Z", list(AA)] = Zv; M.loc[list(AA), "Z"] = Zv
    M.loc["B", "B"] = BB; M.loc["Z", "Z"] = ZZ; M.loc["B", "Z"] = M.loc["Z", "B"] = BZ
    M.loc["X", :] = -1; M.loc[:, "X"] = -1
    smin = int(S.min())
    M.loc["*", :] = smin; M.loc[:, "*"] = smin; M.loc["*", "*"] = 1
    H = float((q * s).sum()); E = float((np.outer(p, p) * s).sum())
    hdr = ["# CAPSUM40 amino acid substitution matrix (clan-held-out, family-capped Pfam SUbstitution Matrix)",
           "# Built from Pfam 39.0 seed alignments, BLOSUM-style clustering at 40% identity,",
           "# core match columns only, each family's weight capped at 50 effective pairs,",
           "# 375+215 Pfam clans held out for testing/validation.",
           f"# Units = half-bits. Relative entropy H = {H:.3f} bits; expected score = {E:.3f} bits",
           f"# Lowest score = {smin}, highest score = {int(S.max())}. Tuned gaps (parasail Smith-Waterman): open 9, extend 1",
           "# B, Z: log-odds of pooled D/N and E/Q frequencies; X = -1; * = lowest score."]
    lines = hdr + ["   " + "  ".join(f"{c:>2}" for c in order)]
    for r in order:
        lines.append(f"{r} " + " ".join(f"{int(M.loc[r, c]):>3}" for c in order))
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")
    return S, p


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", default="work")
    ap.add_argument("--vtml80", default="matrices/reference/VTML80.out")
    ap.add_argument("--matrices", default="matrices")
    ap.add_argument("--results", default="results")
    a = ap.parse_args()
    os.makedirs(os.path.join(a.matrices, "candidates"), exist_ok=True)
    os.makedirs(a.results, exist_ok=True)

    mats, scheme, pbg, cnt40 = candidate_matrices(a.work)
    for n, S in mats.items():
        write_20(os.path.join(a.matrices, "candidates", f"{n}.txt"), S,
                 f"# {n} ({scheme[n]}), Pfam 39.0 training clans, half-bits\n")
    S, p = write_capsum40(os.path.join(a.matrices, "CAPSUM40.txt"), cnt40)
    pd.DataFrame([p.round(5)], columns=list(AA)).to_csv(
        os.path.join(a.matrices, "CAPSUM40_background_frequencies.csv"), index=False)

    allm, sch, pbg = all_matrices(a.work, a.vtml80)
    props = pd.DataFrame([(n, sch[n], rel_entropy_bits(M, pbg), lam(M, pbg), int(M.min()), int(M.max()))
                          for n, M in allm.items()],
                         columns=["matrix", "scheme", "H_bits", "lambda", "min", "max"])
    props.to_csv(os.path.join(a.results, "matrix_properties.csv"), index=False)
    print(props.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
