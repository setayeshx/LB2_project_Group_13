# Motif-based signal peptide prediction (von Heijne, 1986)

This part of the project implements the classic statistical approach of von Heijne for predicting secretory signal peptides (SPs) from the N-terminus of a protein. It is the baseline against which the SVM and the ESM-2 + MLP models are compared.

> von Heijne G. (1986). *A new method for predicting signal sequence cleavage sites.* Nucleic Acids Research 14(11):4683-4690.

## 1. Idea

Signal peptides share a recognisable pattern around the cleavage site: a hydrophobic core followed by small, neutral residues at positions -3 and -1 (the "(-3,-1) rule"). The method captures this with a **position-specific weight matrix (PSWM)** built from experimentally validated SPs:

1. Extract a fixed window around the known cleavage site of every positive example.
2. Count residues at each window position and convert counts to frequencies.
3. Compare these frequencies to the background amino acid frequencies of SwissProt (log-odds).
4. To score a new protein, slide the window along its N-terminus and keep the **maximum** window score.
5. Call the protein a signal peptide if this score exceeds a threshold learned on validation data.

## 2. Method details

| Item | Choice |
|---|---|
| Window | 15 positions: -13 ... -1 and +1, +2 around the cleavage site (there is no position 0) |
| Positives | `seq[c-13 : c+2]`, where `c` is the UniProt cleavage site (last residue of the SP) |
| Pseudocounts | +1 added to every cell, so no probability is zero |
| Frequencies | `count / (N + 20)` at each position (rows sum to 1) |
| Background | SwissProt amino acid frequencies (renormalised to sum to 1) |
| Weights | `W[i, a] = log2( P_SP(a at i) / P_bg(a) )` |
| Region scanned | first 90 residues of each protein |
| Window score | sum of the 15 weights for the residues in the window |
| Protein score | maximum window score over the scanned region |
| Unknown residues | X, U, B, Z, etc. are not counted when building the PSWM and contribute 0 when scoring |

A positive weight means a residue is enriched at that position in signal peptides, a negative weight means it is depleted.

## 3. Data

All data come from `master_dataset.tsv` (one row per protein) and FASTA files with the sequences.

| Column | Meaning |
|---|---|
| `accession` | UniProt accession (key used to match FASTA entries) |
| `label` | 1 = signal peptide, 0 = no signal peptide |
| `set` | `training` (used for cross-validation) or `benchmarking` (blind test) |
| `cv_fold` | fold 1-5 for training proteins, -1 for the benchmark |
| `cleavage_site` | last residue of the SP (positives only) |
| `tm_first_90` | negatives only: True if a transmembrane helix lies within the first 90 residues |

| Set | Negatives | Positives | Total |
|---|---|---|---|
| Training (5 folds) | 7,266 | 882 | 8,148 |
| Benchmark | 1,816 | 221 | 2,037 |

Positive rate is about 10.8% in every fold and in the benchmark. Sequences are non-redundant (clustered beforehand), so homologous proteins do not cross folds.

Required FASTA files (the notebook joins them to the table by accession):
`train_sp.fasta` and `bench_sp.fasta` (positives) and `negative-no-SP.fasta` (negatives).

## 4. Validation scheme

**5-fold cross-validation with a separate validation fold.** Each cycle uses three roles:

| Cycle | Train folds | Validation | Test |
|---|---|---|---|
| 1 | 3, 4, 5 | 2 | 1 |
| 2 | 1, 4, 5 | 3 | 2 |
| 3 | 1, 2, 5 | 4 | 3 |
| 4 | 1, 2, 3 | 5 | 4 |
| 5 | 2, 3, 4 | 1 | 5 |

In each cycle:
1. **Build the PSWM from the positives of the training folds only.**
2. Score the validation fold and choose the threshold that maximises F1 on its precision-recall curve.
3. Apply that threshold to the test fold and record the metrics.

The final threshold is the mean of the five validation thresholds. Reported CV performance is the mean and standard error over the five test folds.

**Blind benchmark.** The final PSWM is built from all training positives (folds 1-5). It is applied together with the averaged threshold to the benchmark set, which is not used for any earlier step.

As a control, the notebook can also run the cross-validation with a PSWM built on all folds (`leaky=True`) to show how much information sharing between train and test inflates the metrics.

## 5. Metrics

Accuracy, sensitivity (recall), positive predictive value (precision), F1 and Matthews correlation coefficient (MCC). MCC and the precision-recall curve are the most informative because the classes are imbalanced (about 11% positives). On the benchmark, false-positive rates are also reported separately for negatives with and without an N-terminal transmembrane helix, since TM helices resemble the hydrophobic core of a signal peptide.

## 6. How to run

```bash
pip install numpy pandas matplotlib seaborn scikit-learn
jupyter notebook vonHeijne_clean.ipynb
```

1. Put `master_dataset.tsv` and the three FASTA files in the working directory (or set `DATA_DIR` and `FASTA_FILES` in the configuration cell).
2. Run the notebook top to bottom. It checks that every accession in the table has a sequence, that the window length is always 15, and that benchmark and training sets do not overlap.

## 7. Outputs

| File | Content |
|---|---|
| `vonHeijne_cv_results.tsv` | mean and standard error of each metric over the 5 test folds |
| `vonHeijne_bench_res.txt` | threshold, confusion matrix and metrics on the benchmark |
| `vonHeijne_final.tsv` | benchmark proteins with score and prediction (used to compare methods) |

Figures: PSWM heatmap (log2 odds, residues x positions), validation precision-recall curves, benchmark confusion matrix.

## 8. Results

*To be filled in after running the notebook.*

| | Accuracy | Sensitivity | PPV | F1 | MCC |
| 0.936|0.719|0.7|---|---|---|
| Cross-validation (mean ± SEM) | | | | | |
| Blind benchmark | | | | | |

Threshold (mean of five folds): `...`
False-positive rate, negatives without N-terminal TM: `...`; with N-terminal TM: `...`

## 9. Limitations

- A PSWM treats positions as independent, so it cannot model interactions between residues.
- The method needs a single window that looks like a cleavage site, so it has no explicit model of the N-terminal charged region or the hydrophobic core length.
- Signal anchors and N-terminal transmembrane helices are expected to be the main source of false positives.
