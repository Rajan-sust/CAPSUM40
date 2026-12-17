#!/usr/bin/env bash
# Reproduce every result in the paper, from the Pfam download to the figures.
# Total runtime about 35 minutes on 2 cores.
set -euo pipefail
cd "$(dirname "$0")"

{ [ -f pfam/Pfam-A.seed.gz ] && [ -f matrices/reference/VTML80.out ]; } || bash scripts/00_download_pfam.sh
python scripts/01_count_substitutions.py      # ~5 min: split, counts, benchmark sequences
python scripts/02_build_matrices.py           # matrices/, results/matrix_properties.csv
python scripts/07_export_benchmark_sets.py    # data/benchmark/
python scripts/03_benchmark.py --set val      # ~20 min: 17 matrices x 12 gap settings
python scripts/04_select.py                   # gap and matrix selection on validation
python scripts/03_benchmark.py --set test     # ~5 min: selected settings, held-out clans
python scripts/05_bootstrap.py                # paired bootstrap intervals
python scripts/06_figures.py                  # figures/
