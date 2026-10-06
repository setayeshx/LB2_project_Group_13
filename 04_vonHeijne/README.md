# Stage 4: Motif-based signal peptide prediction (von Heijne, 1986)

**Objective**
This part of the project implements the classic statistical approach of von Heijne for predicting secretory signal peptides (SPs) from the N-terminus of a protein. It works as the baseline against which the SVM and the ESM-2 + MLP models are compared against.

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

| Evaluation | Accuracy | Sensitivity | PPV | F1 | MCC |
|---|---|---|---|---|---|
| **Cross-validation (mean ± SEM)** | 0.94 ± 0.00 | 0.71 ± 0.02 | 0.70 ± 0.02 | 0.70 ± 0.02 | 0.67 ± 0.02 |
| **Blind benchmark** | 0.94 | 0.72 | 0.70 | 0.71 | 0.67 |

- **Threshold (mean of five folds):** `9.295` (individual fold thresholds: 9.33, 9.16, 9.52, 9.05, 9.41)
- **False-positive rate (negatives without N-terminal TM):** `2.77%` (45 false positives out of 1,622)
- **False-positive rate (negatives with N-terminal TM):** `11.86%` (23 false positives out of 194)

---

### Visualizations & Performance Breakdown

#### Position-Specific Weight Matrix (PSWM)
<img width="694" height="714" alt="pswm_heatmap" src="https://github.com/user-attachments/assets/9da36cdf-d796-4709-a3ce-b9a9c8bfd69e" />


The log2 odds heatmap highlights the canonical signal sequence motifs:
- **Hydrophobic core (-13 to -6):** Strong preference for hydrophobic amino acids, particularly **Leucine (L)**, **Alanine (A)**, **Phenylalanine (F)**, and **Cysteine (C)**. Charged residues (**D, E, K, R**) are heavily depleted in this region.
- **The (-3, -1) Rule:** Clear enrichment of small, uncharged residues at position -3 (notably **Alanine**) and position -1 (**Alanine** and **Glycine**), matching the cleavage specificity of signal peptidase I.

#### Cross-Validation & Benchmark Comparison
 <img width="1500" height="880" alt="cv_vs_benchmark" src="https://github.com/user-attachments/assets/cdc7ea8a-63b1-42d8-84e4-e86ed6ba71d4" />


Performance between 5-fold cross-validation and the blind benchmark is extremely consistent across all metrics, confirming that the average threshold (`9.295`) generalizes well without overfitting to the training split.

#### Validation & Benchmark Precision-Recall Curves
| Validation PR Curves | Blind Benchmark PR Curve |
| :---: | :---: |
| <img width="1120" height="1000" alt="benchmark_pr_curve" src="https://github.com/user-attachments/assets/a9b8967c-8ba6-4c03-8c58-b1abbcd59344" />|<img width="559" height="441" alt="validation_pr_curves" src="https://github.com/user-attachments/assets/a2ed5454-1c2e-4d98-b4f4-ce4cd970c007" />|


The PR curves demonstrate robust model calibration:
- Validation thresholds across all 5 folds remained tightly bounded between `9.05` and `9.52`.
- On the blind benchmark, the model achieves an **Average Precision (AP) of 0.77**, substantially outperforming a random baseline (`0.11`). At the optimal threshold (`9.295`), the model achieves **72% recall (Sensitivity)** at **70% precision (PPV)**.

#### Confusion Matrix & Score Distributions
| Benchmark Confusion Matrix | Score Distributions |
| :---: | :---: |
| ![Blind Benchmark Confusion Matrix] <img width="960" height="840" alt="benchmark_confusion_matrix" src="https://github.com/user-attachments/assets/c516a40c-a721-45ef-9d77-2771d7dda39e" />| ![Score Distributions]<img width="1600" height="919" alt="benchmark_score_distribution" src="https://github.com/user-attachments/assets/d7a3683a-1fec-458d-b5ff-090dcc34aa47" />
 

Analyzing the maximum PSWM score distributions reveals key performance drivers:
- **Signal Peptides vs. Standard Negatives:** Non-TM negative proteins (blue) score mostly below zero (median around `1.0`), separating well from True Signal Peptides (green, median around `11.5`).
- **N-Terminal Transmembrane Helices as False Positive Drivers:** Transmembrane helices occurring within the first 90 residues (orange) exhibit a distribution shifted rightward toward higher positive scores (median around `6.0`). Because hydrophobic TM domains mimic the hydrophobic h-region of signal peptides, they account for **23 out of the 68 false positives** on the benchmark despite comprising a minority of negative samples (194/1816), raising the false-positive rate from **2.77%** to **11.86%**.
## 9. Limitations

- A PSWM treats positions as independent, so it cannot model interactions between residues.
- The method needs a single window that looks like a cleavage site, so it has no explicit model of the N-terminal charged region or the hydrophobic core length.
- Signal anchors and N-terminal transmembrane helices are expected to be the main source of false positives.
