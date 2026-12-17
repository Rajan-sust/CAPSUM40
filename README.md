# CAPSUM40

**A clan-validated amino acid substitution matrix from Pfam for remote protein homology search**

CAPSUM40 (clan-held-out, family-capped Pfam SUbstitution Matrix, clustered at 40% identity) is a 20×20 log-odds scoring matrix in half-bits for protein sequence alignment and database search. It was derived from Pfam 39.0 seed alignments with whole Pfam clans held out for validation and testing, so it was never trained on any relative of the test proteins that Pfam recognises.

This repository holds the matrix, the data splits, the code that reproduces every result, and the LaTeX source of the manuscript:

> Raju RS, Rahman MS. CAPSUM40: a clan-validated amino acid substitution matrix from Pfam improves remote homology detection over BLOSUM62. *Manuscript submitted.*

## Main result

On 800 queries from 160 Pfam clans held out from training, with gap penalties tuned for each matrix on separate validation clans:

| Matrix | Gaps (open/extend) | Same family, sensitivity to 1st false positive | Other family in same clan, sensitivity to 5th false positive |
| --- | --- | --- | --- |
| **CAPSUM40** | 9/1 | **92.4%** | **2.11%** |
| BLOSUM62 | 12/1 | 90.9% | 1.81% |
| BLOSUM62 | 11/1 | 91.0% | 1.81% |

Paired per-query difference against BLOSUM62 (12/1), with 95% bootstrap intervals:

- same family: **+1.50 percentage points** (0.75 to 2.31)
- other family in the same clan: **+0.30 points**, or **+16.6% relative** (2.0 to 32.9%)

Matrices built by standard BLOSUM clustering of the same Pfam data at 45–50% identity performed equally well. The gain comes from current alignment data and a lower relative entropy (0.41 bits), not from the counting scheme. See the manuscript for all comparisons and limitations: in particular, the benchmark is defined by Pfam clans, and results on SCOPe or CATH have not yet been measured.

## Using the matrix

| File | Contents |
| --- | --- |
| [`matrices/CAPSUM40.txt`](matrices/CAPSUM40.txt) | 24-letter matrix in NCBI format (20 amino acids plus B, Z, X, `*`), half-bit units |
| [`matrices/CAPSUM40_background_frequencies.csv`](matrices/CAPSUM40_background_frequencies.csv) | the 20 background frequencies, for composition adjustment and Karlin–Altschul statistics |

Properties: scores from −4 to +9; relative entropy 0.41 bits; λ = 0.349 nats per score unit under its background.

Recommended gap penalties are **open 9, extend 1 in parasail's convention**. Aligners charge gaps differently, so retune gap penalties for other tools. Tools that read custom matrices include SSEARCH/FASTA, parasail, MMseqs2 and LAST. NCBI BLAST+ supports gapped statistics only for its built-in matrices.

Example with parasail (Python):

```python
import parasail

matrix = parasail.Matrix("matrices/CAPSUM40.txt")
result = parasail.sw_striped_16(query, target, 9, 1, matrix)
print(result.score)
```

## Repository layout

```
matrices/
  CAPSUM40.txt                          the proposed matrix (NCBI format)
  CAPSUM40_background_frequencies.csv
  candidates/                           all 16 trained candidate matrices (20x20)
  reference/                            VTML80 is downloaded here by step 0 (from MMseqs2)
data/
  clan_split.tsv                        every Pfam 39.0 family: clan and role (train / val / test)
  benchmark/validation_set.{tsv,fasta}  5,283 sequences, 120 clans, 300 queries
  benchmark/test_set.{tsv,fasta}        7,940 sequences, 160 clans, 800 queries
results/
  matrix_properties.csv                 relative entropy and lambda of all 21 matrices
  validation_grid.csv                   17 matrices x 12 gap settings
  validation_by_matrix.csv              selected gaps and mean rank per matrix (Table 1)
  selected_gaps.csv
  test_results.csv                      held-out test results (Table 2)
  test_per_query.csv                    per-query sensitivities on the test set
  paired_bootstrap.csv                  CAPSUM40 minus each comparator, 95% CIs
  paired_change_vs_blosum62.csv         data for Figure 2
  test_summary_ci.csv
figures/                                Figures 1-3 of the manuscript
scripts/                                the pipeline (see below)
manuscript/                             LaTeX source, bibliography and compiled PDF
```

## Reproducing the results

Requirements: Python 3.9 or later and the packages in `requirements.txt`.

```bash
pip install -r requirements.txt
bash run_all.sh
```

`run_all.sh` downloads Pfam 39.0 (about 235 MB) and the VTML80 reference matrix, then runs every step, in about 35 minutes on two cores:

| Step | Script | Output |
| --- | --- | --- |
| 0 | `00_download_pfam.sh` | `pfam/Pfam-A.seed.gz`, `pfam/Pfam-A.clans.tsv.gz`, `matrices/reference/VTML80.out` |
| 1 | `01_count_substitutions.py` | clan split, weighted substitution counts, benchmark sequences (`work/`) |
| 2 | `02_build_matrices.py` | all candidate matrices, CAPSUM40, matrix properties |
| 3 | `07_export_benchmark_sets.py` | `data/benchmark/` |
| 4 | `03_benchmark.py --set val` | validation grid |
| 5 | `04_select.py` | gap setting per matrix; best matrix by mean rank |
| 6 | `03_benchmark.py --set test` | held-out test results |
| 7 | `05_bootstrap.py` | paired bootstrap intervals |
| 8 | `06_figures.py` | figures |

All random steps use fixed seeds (clan split 20261216; sub-sampling 1; benchmark sets 7 and 11; bootstrap 5 and 9), so the published matrix and tables are reproduced exactly.

### Method in brief

1. **Split.** Pfam clans are assigned at random to test (375 clans), validation (215) and training (the rest, plus all families without a clan).
2. **Counting.** In each training family, up to 150 seed sequences are used, restricted to core match columns (at least 50% residues). Sequences are clustered by single linkage at 40% identity. Pairs from different clusters A and B are counted with weight 1/(|A|·|B|), and each family's total weight is capped at 50 effective pairs.
3. **Scores.** s(a,b) = round[2·log2(q(a,b) / p(a)p(b))].
4. **Benchmark.** Full Smith–Waterman (parasail) of each query against every sequence of its set. Hits are ranked by λS − ln(length). Same-family hits are true positives in the family tier; other families in the query's clan are true positives in the clan tier; other clans are false positives.
5. **Selection.** Gaps and the matrix are chosen on validation clans by mean rank over six measures, then the test clans are scored once.

## Licences

- Code (`scripts/`, `run_all.sh`): MIT licence, see [`LICENSE`](LICENSE).
- Matrices, data splits, results, figures and manuscript: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- Benchmark sequences are taken from Pfam seed alignments, which Pfam releases under CC0.

## Citation

If you use CAPSUM40, please cite the paper above (details in [`CITATION.cff`](CITATION.cff)).

## Contact

Rajan Saha Raju, Department of Computer Science & Engineering and ICT Cell, Shahjalal University of Science and Technology, Sylhet 3114, Bangladesh.
