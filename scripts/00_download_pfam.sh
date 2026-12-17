#!/usr/bin/env bash
# Download the Pfam 39.0 files used in the paper (about 235 MB) and the VTML80 reference matrix.
# Pfam's "current_release" folder moves on with each release; if 39.0 is no longer
# current, use https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam39.0/ instead.
set -euo pipefail
BASE="${PFAM_BASE:-https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam39.0}"
mkdir -p pfam
for f in Pfam-A.seed.gz Pfam-A.clans.tsv.gz relnotes.txt; do
  curl -fL -C - --retry 20 --retry-delay 3 -o "pfam/$f" "$BASE/$f"
done
head -3 pfam/relnotes.txt

# VTML80 reference matrix, as distributed with MMseqs2 (fetched, not redistributed here)
mkdir -p matrices/reference
curl -fL --retry 5 -o matrices/reference/VTML80.out \
  https://raw.githubusercontent.com/soedinglab/MMseqs2/master/data/VTML80.out
