# Stage 4 — von Heijne method

## Overview

In Stage 4 we implemented the von Heijne method for signal peptide detection.

The method builds a position-specific weight matrix (PSWM) from known signal peptide cleavage sites and then uses this matrix to score the N-terminal part of each protein.

We use it as a baseline that can later be compared with the SVM model.

## Data

The Stage 2 folder in this repository currently contains:

| Set | Negative | Positive | Total |
|---|---:|---:|---:|
| Training | 7,265 | 883 | 8,148 |
| Benchmark | 1,817 | 221 | 2,038 |
| **Total** | **9,082** | **1,104** | **10,186** |

The Stage 4 input is slightly different. It contains 10,185 proteins instead of 10,186 because `O96935` is not present in the Stage 4 input.

The Stage 4 run reported below therefore used:

| Set | Negative | Positive | Total |
|---|---:|---:|---:|
| Training | 7,266 | 882 | 8,148 |
| Benchmark | 1,816 | 221 | 2,037 |
| **Total** | **9,082** | **1,103** | **10,185** |

The results below are the actual saved outputs from this Stage 4 run.

## Method

For every positive training protein, we extract a 15-residue region around the known cleavage site:

- positions **-13 to -1**
- positions **+1 and +2**

There is no position 0.

The PSWM is built using:

- pseudocount = **1**
- SwissProt amino-acid frequencies as background
- log2 odds for the matrix values

To score a protein, only the first **90 residues** are used. A 15-residue window is moved along this region and each window receives a PSWM score.

The highest score is used as the final score for that protein.

Non-standard amino acids such as `X`, `B`, `Z`, or `U` are ignored when the matrix is built and contribute 0 during scoring.

## Cross-validation

We used the five folds from the training set.

| Cycle | Training folds | Validation fold | Test fold |
|---|---|---|---|
| 1 | 3, 4, 5 | 2 | 1 |
| 2 | 1, 4, 5 | 3 | 2 |
| 3 | 1, 2, 5 | 4 | 3 |
| 4 | 1, 2, 3 | 5 | 4 |
| 5 | 2, 3, 4 | 1 | 5 |

For each cycle:

1. The PSWM is built only from positive proteins in the training folds.
2. The validation fold is scored.
3. A precision-recall curve is calculated.
4. The threshold with the highest F1 score is selected.
5. That threshold is then used on the test fold.

The benchmark set is not used to choose the threshold.

The final benchmark threshold is the mean of the five validation thresholds.

## Cross-validation results

Average results over the five test folds:

| Metric | Mean | SEM |
|---|---:|---:|
| Accuracy | 0.935 | 0.004 |
| Sensitivity | 0.710 | 0.021 |
| PPV | 0.696 | 0.019 |
| F1 | 0.702 | 0.018 |
| MCC | 0.666 | 0.021 |

The mean threshold was **9.295**.

## Benchmark results

A final PSWM was built using all positive proteins in the Stage 4 training set.

The benchmark set was then scored using the threshold **9.295**.

Confusion matrix:

```text
[[1748   68]
 [  62  159]]
```

| Metric | Value |
|---|---:|
| Accuracy | 0.936 |
| Sensitivity | 0.719 |
| PPV | 0.700 |
| F1 | 0.710 |
| MCC | 0.674 |

## False positives and transmembrane helices

We also checked whether the false positives were related to N-terminal transmembrane helices.

This is important because transmembrane helices and signal peptides can both contain strongly hydrophobic regions.

Among the negative benchmark proteins:

| Group | Proteins | False positives | False-positive rate |
|---|---:|---:|---:|
| No N-terminal TM | 1,622 | 22 | 1.36% |
| N-terminal TM | 194 | 46 | 23.71% |

So **46 of the 68 false positives** have an N-terminal transmembrane helix.

This shows that proteins with an N-terminal TM helix are much harder for the von Heijne method and are a major source of false-positive predictions.

## Output files

The notebook produces:

- `vonHeijne_cv_results.tsv` — mean cross-validation results and SEM
- `vonHeijne_bench_res.txt` — final threshold, confusion matrix and benchmark metrics
- `vonHeijne_final.tsv` — benchmark proteins with their score and predicted class

The notebook also displays the PSWM heatmap, validation precision-recall curves and benchmark confusion matrix.

## Extra note

The notebook contains a `leaky=True` run only as a comparison/check.

The results reported above come from the proper `leaky=False` cross-validation procedure, where the PSWM is built only from the training folds in each cycle.
