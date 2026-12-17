#!/usr/bin/env python3
"""Export the validation and test benchmark sets as TSV and FASTA (data/benchmark/).

Each row is one database sequence: Pfam seed name, family, clan, and whether it
was used as a query. The FASTA headers carry the same fields.
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(__file__))
from common import benchmark_sets


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", default="work")
    ap.add_argument("--out", default="data/benchmark")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    sets = benchmark_sets(os.path.join(a.work, "bench_seqs.csv"))
    for label, (db, q) in zip(["validation", "test"], sets):
        d = db[["name", "fam", "clan", "seq"]].copy()
        d["is_query"] = False
        d.loc[d.index[q], "is_query"] = True
        d[["name", "fam", "clan", "is_query"]].to_csv(os.path.join(a.out, f"{label}_set.tsv"), sep="\t", index=False)
        with open(os.path.join(a.out, f"{label}_set.fasta"), "w") as f:
            for r in d.itertuples():
                f.write(f">{r.name} fam={r.fam} clan={r.clan} query={int(r.is_query)}\n")
                for i in range(0, len(r.seq), 60):
                    f.write(r.seq[i:i + 60] + "\n")
        print(f"{label}: {len(d)} sequences, {int(d.is_query.sum())} queries")


if __name__ == "__main__":
    main()
