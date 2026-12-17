"""Shared constants and helpers for the CAPSUM40 pipeline."""
import numpy as np
import pandas as pd
from scipy.optimize import brentq

AA = "ARNDCQEGHILKMFPSTWYV"

# Counting-scheme parameters (Methods 2.2-2.3)
NMAX = 150          # max seed sequences kept per family
PAIRMAX = 4000      # max sequence pairs per family
FAMCAP_WINDOW = 20.0  # family weight cap, identity-window scheme
FAMCAP_CLUSTER = 50.0  # family weight cap, capped Pfam-BLOSUM scheme
WINDOWS = [(0.10, 0.25), (0.15, 0.30), (0.20, 0.35), (0.25, 0.40),
           (0.30, 0.45), (0.35, 0.50), (0.40, 0.60), (0.50, 0.70)]
CLUST = [0.45, 0.50, 0.62, 0.80]        # Pfam-BLOSUM (uncapped)
CLUST_CAPPED = [0.40, 0.45, 0.50, 0.62]  # capped Pfam-BLOSUM; 0.40 = CAPSUM40

SPLIT_SEED = 20261216   # clan split
COUNT_SEED = 1          # family/pair sub-sampling
VAL_SEED, TEST_SEED = 7, 11  # benchmark set sampling

THIRD_BIT = {"BLOSUM45", "BLOSUM50", "BLOSUM80", "PAM250"}

lut = np.full(256, 20, np.int8)
for _i, _a in enumerate(AA):
    lut[ord(_a)] = _i


def window_name(lo, hi):
    return f"W{int(lo * 100)}-{int(hi * 100)}"


def logodds(cnt):
    """Symmetrised target frequencies q, background p and log2-odds (bits)."""
    q = np.asarray(cnt).reshape(21, 21)[:20, :20]
    q = (q + q.T) / 2
    q = q / q.sum()
    p = q.sum(1)
    return q, p, np.log2(q / np.outer(p, p))


def to_half_bits(s_bits):
    return np.rint(2 * s_bits).astype(int)


def lam(S, p):
    """Ungapped Karlin-Altschul lambda (nats per score unit) for integer matrix S."""
    return brentq(lambda l: (np.outer(p, p) * np.exp(l * S)).sum() - 1, 1e-3, 5)


def rel_entropy_bits(S, p):
    """Relative entropy (bits/pair) of integer matrix S under background p."""
    l = lam(S, p)
    q = np.outer(p, p) * np.exp(l * S)
    return float((q * l * S).sum() / np.log(2))


def read_ncbi_matrix(path):
    """Read an NCBI/MMseqs2-style matrix file; return 20x20 int array in AA order."""
    df = pd.read_csv(path, sep=r"\s+", comment="#", index_col=0)
    return df.loc[list(AA), list(AA)].values.astype(int)


def classic_matrix(name):
    from Bio.Align import substitution_matrices as SM
    m = SM.load(name)
    return np.array([[m[a][b] for b in AA] for a in AA]).astype(int)


def components(adj):
    """Connected components (single linkage) of a boolean adjacency matrix."""
    n = adj.shape[0]
    lab = -np.ones(n, int)
    c = 0
    for s in range(n):
        if lab[s] >= 0:
            continue
        stack = [s]
        lab[s] = c
        while stack:
            u = stack.pop()
            for v in np.nonzero(adj[u] & (lab < 0))[0]:
                lab[v] = c
                stack.append(v)
        c += 1
    return lab


def make_set(df, n_clans, n_q, per_fam, seed):
    """Benchmark database and query indices (Methods 2.5)."""
    r = np.random.default_rng(seed)
    clans = r.permutation(df.clan.unique())[:n_clans]
    d = df[df.clan.isin(clans)].groupby("fam").head(per_fam).reset_index(drop=True)
    fsz = d.groupby("fam")["fam"].transform("size")
    qi = r.choice(np.nonzero((fsz >= 2).values)[0], n_q, replace=False)
    return d, qi


def benchmark_sets(bench_csv):
    bs = pd.read_csv(bench_csv)
    bs = bs[bs.seq.str.fullmatch(f"[{AA}]+")].copy()
    val_db, val_q = make_set(bs[bs.role == "val"], 120, 300, 3, VAL_SEED)
    test_db, test_q = make_set(bs[bs.role == "test"], 160, 800, 3, TEST_SEED)
    return (val_db, val_q), (test_db, test_q)
