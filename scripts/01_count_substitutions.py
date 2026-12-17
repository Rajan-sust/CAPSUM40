#!/usr/bin/env python3
"""Step 1: clan-level split, weighted substitution counts and benchmark sequences.

Reads Pfam-A.seed.gz and Pfam-A.clans.tsv.gz (Pfam 39.0) and writes:
  clan_split.tsv      family -> clan -> role (train / val / test)
  counts.npz          identity-window counts (8) and Pfam-BLOSUM counts (4)
  counts_capped.npz   capped Pfam-BLOSUM counts (4); index 0 = CAPSUM40
  bench_seqs.csv      up to 4 seed domain sequences per validation/test family

Two passes over the seed file, each with its own random generator (seed 1),
exactly as in the published analysis, so outputs are bit-for-bit reproducible.
Runtime: about 5 minutes on one core.
"""
import argparse
import gzip
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from common import (AA, CLUST, CLUST_CAPPED, COUNT_SEED, FAMCAP_CLUSTER, FAMCAP_WINDOW,
                    NMAX, PAIRMAX, SPLIT_SEED, WINDOWS, components, lut)


def clan_split(clans_tsv):
    cl = pd.read_csv(clans_tsv, sep="\t", header=None,
                     names=["fam", "clan", "clan_id", "fam_id", "desc"])
    cl["clan"] = cl["clan"].fillna("")
    sizes = cl[cl.clan != ""].groupby("clan").size()
    multi = sorted(sizes[sizes >= 2].index)
    perm = np.random.default_rng(SPLIT_SEED).permutation(multi)
    n = len(perm)
    test_cl = set(perm[:int(0.35 * n)])
    val_cl = set(perm[int(0.35 * n):int(0.55 * n)])
    cl["role"] = ["test" if c in test_cl else "val" if c in val_cl else "train" for c in cl.clan]
    return cl[["fam", "fam_id", "clan", "clan_id", "role"]]


def read_families(seed_gz):
    """Yield (accession, names, aligned rows) for each family in a Stockholm file."""
    acc, names, rows = None, [], []
    with gzip.open(seed_gz, "rt", encoding="latin-1") as fh:
        for line in fh:
            if line.startswith("#=GF AC"):
                acc = line.split()[2].split(".")[0]
            elif line.startswith("//"):
                if acc and rows and len(set(map(len, rows))) == 1:
                    yield acc, names, rows
                acc, names, rows = None, [], []
            elif line.startswith("#") or not line.strip():
                continue
            else:
                nm, s = line.split()
                names.append(nm)
                rows.append(s)


def encode(rows, rng):
    """Sub-sample, keep core match columns, compute pairwise identity and sampled pairs."""
    if len(rows) > NMAX:
        keep = rng.choice(len(rows), NMAX, replace=False)
        rows = [rows[i] for i in keep]
    B = np.frombuffer("".join(rows).encode("latin-1"), np.uint8).reshape(len(rows), -1)
    match = ((B >= 65) & (B <= 90)) | (B == 45)          # upper case or '-'
    B = B[:, match.any(0)]
    X = lut[B]
    V = X < 20
    core = V.mean(0) >= 0.5
    X, V = X[:, core], V[:, core]
    N, L = X.shape
    if L < 20:
        return None
    O = np.zeros((N, L, 20), np.float32)
    ii, jj = np.nonzero(V)
    O[ii, jj, X[ii, jj]] = 1
    O = O.reshape(N, -1)
    ident = O @ O.T
    Vf = V.astype(np.float32)
    al = Vf @ Vf.T
    pid = np.where(al >= 20, ident / np.maximum(al, 1), -1.0)
    return X, L, pid


def sample_pairs(pid, rng):
    N = pid.shape[0]
    iu, ju = np.triu_indices(N, 1)
    ok = pid[iu, ju] >= 0
    iu, ju = iu[ok], ju[ok]
    if len(iu) == 0:
        return None
    if len(iu) > PAIRMAX:
        s = rng.choice(len(iu), PAIRMAX, replace=False)
        scale = len(iu) / PAIRMAX
        iu, ju = iu[s], ju[s]
    else:
        scale = 1.0
    return iu, ju, scale


def pass_main(seed_gz, role, fam2clan):
    """Identity-window and uncapped Pfam-BLOSUM counts; benchmark sequences."""
    rng = np.random.default_rng(COUNT_SEED)
    cnt_win = np.zeros((len(WINDOWS), 441))
    cnt_cl = np.zeros((len(CLUST), 441))
    bench = []
    for nfam, (acc, names, rows) in enumerate(read_families(seed_gz), 1):
        r = role.get(acc, "train")
        if r != "train":
            seqs = ["".join(ch for ch in s if ch.isalpha()).upper() for s in rows]
            idx = [i for i, s in enumerate(seqs) if 50 <= len(s) <= 600]
            rng.shuffle(idx)
            bench.extend((acc, fam2clan[acc], r, names[i], seqs[i]) for i in idx[:4])
            continue
        if len(rows) < 2:
            continue
        enc = encode(rows, rng)
        if enc is None:
            continue
        X, L, pid = enc
        w = 1.0 / np.maximum((pid >= 0.8).sum(1), 1)
        sp = sample_pairs(pid, rng)
        if sp is None:
            continue
        iu, ju, scale = sp
        p = pid[iu, ju]
        a, b = X[iu], X[ju]
        m = (a < 20) & (b < 20)
        code = a.astype(np.int32) * 21 + b
        pw = w[iu] * w[ju] * scale
        for k, (lo, hi) in enumerate(WINDOWS):
            sel = (p >= lo) & (p < hi)
            if not sel.any():
                continue
            f = min(1.0, FAMCAP_WINDOW / pw[sel].sum())
            ww = np.repeat((pw[sel] * f)[:, None], L, 1)[m[sel]]
            cnt_win[k] += np.bincount(code[sel][m[sel]], ww, 441)
        for k, t in enumerate(CLUST):
            lab = components(pid >= t)
            cs = np.bincount(lab)
            sel = lab[iu] != lab[ju]
            if not sel.any():
                continue
            cw = scale / (cs[lab[iu[sel]]] * cs[lab[ju[sel]]])
            ww = np.repeat(cw[:, None], L, 1)[m[sel]]
            cnt_cl[k] += np.bincount(code[sel][m[sel]], ww, 441)
        if nfam % 10000 == 0:
            print(f"  pass 1: {nfam} families", flush=True)
    return cnt_win, cnt_cl, bench


def pass_capped(seed_gz, role):
    """Capped Pfam-BLOSUM counts (CAPSUM40 = threshold 0.40)."""
    rng = np.random.default_rng(COUNT_SEED)
    cnt = np.zeros((len(CLUST_CAPPED), 441))
    for acc, names, rows in read_families(seed_gz):
        if role.get(acc, "train") != "train" or len(rows) < 2:
            continue
        enc = encode(rows, rng)
        if enc is None:
            continue
        X, L, pid = enc
        sp = sample_pairs(pid, rng)
        if sp is None:
            continue
        iu, ju, scale = sp
        a, b = X[iu], X[ju]
        m = (a < 20) & (b < 20)
        code = a.astype(np.int32) * 21 + b
        for k, t in enumerate(CLUST_CAPPED):
            lab = components(pid >= t)
            cs = np.bincount(lab)
            sel = lab[iu] != lab[ju]
            if not sel.any():
                continue
            cw = scale / (cs[lab[iu[sel]]] * cs[lab[ju[sel]]])
            cw = cw * min(1.0, FAMCAP_CLUSTER / cw.sum())
            ww = np.repeat(cw[:, None], L, 1)[m[sel]]
            cnt[k] += np.bincount(code[sel][m[sel]], ww, 441)
    return cnt


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seed", default="pfam/Pfam-A.seed.gz", help="Pfam-A.seed.gz (release 39.0)")
    ap.add_argument("--clans", default="pfam/Pfam-A.clans.tsv.gz", help="Pfam-A.clans.tsv.gz")
    ap.add_argument("--out", default="work", help="output folder")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    split = clan_split(a.clans)
    split.to_csv(os.path.join(a.out, "clan_split.tsv"), sep="\t", index=False)
    print(split.role.value_counts().to_string())
    role = dict(zip(split.fam, split.role))
    fam2clan = dict(zip(split.fam, split.clan))

    print("pass 1: identity windows, Pfam-BLOSUM, benchmark sequences")
    cnt_win, cnt_cl, bench = pass_main(a.seed, role, fam2clan)
    np.savez(os.path.join(a.out, "counts.npz"), win=cnt_win, cl=cnt_cl)
    pd.DataFrame(bench, columns=["fam", "clan", "role", "name", "seq"]).to_csv(
        os.path.join(a.out, "bench_seqs.csv"), index=False)
    print("pass 2: capped Pfam-BLOSUM")
    cnt_c = pass_capped(a.seed, role)
    np.savez(os.path.join(a.out, "counts_capped.npz"), clc=cnt_c)
    print("done; benchmark sequences:", len(bench))


if __name__ == "__main__":
    main()
