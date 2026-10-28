# Stage 5 — Random Forest Feature Selection and RBF-SVM Signal Peptide Prediction

**Project:** KIANA_LAB  
**Task:** Protein-level binary classification of secretory signal peptide (SP) presence  
**Status:** Model development, evaluation, and output export completed

## Overview

Stage 5 develops an RBF-kernel support vector machine (SVM) to distinguish proteins annotated with an N-terminal secretory signal peptide (`label = 1`) from proteins in the negative class (`label = 0`). It uses biologically motivated sequence descriptors, Random Forest (RF) feature ranking, standardized features, and nested cross-validation (CV). The final model is evaluated once on a held-out independent benchmark.

This stage is evaluated independently of **Stage 4**, which implemented a classical von Heijne position-specific weight matrix (PSWM). Direct paired model comparisons are reserved for **Stage 6**.

## Data and splitting

| Dataset | Total | Positive | Negative | Purpose |
|---|---:|---:|---:|---|
| Training / development | 8,147 | 882 | 7,265 | Model selection, nested CV, and final model fitting |
| Independent benchmark | 2,038 | 221 | 1,817 | Final held-out evaluation |

- Input training metadata: `training_with_cv_folds_qc.tsv` (including `accession`, `label`, `cv_fold`, and `cleavage_pos`).
- Input training sequences: `training_qc.fasta`, joined to the metadata by accession.
- Input benchmark sequences: `positive_benchmark.fasta` and `negative_benchmark.fasta` (also combined as `benchmark.fasta` in an earlier stage).
- Training proteins have predefined `cv_fold` assignments (folds 1–5); these assignments are preserved throughout Stage 5.
- A training/benchmark accession-overlap check was included in the workflow. **Accession disjointness alone does not establish sequence-identity or homology independence**; any such stronger claim requires a separate documented check.

The quality-controlled training set comes from earlier stages. The previously documented removal of accession **P02809** was part of upstream QC, not a Stage 5 model-based exclusion. Stage 5 retained all **8,147** input training proteins. Noncanonical amino acids (e.g., `U`) are handled by the feature-extraction functions rather than indiscriminately deleting sequences.

## Feature engineering

The initial 22-dimensional baseline combines 20 amino acid composition frequencies from the first `n` residues and two Kyte–Doolittle hydrophobicity descriptors. A further 27 biologically informed descriptors were added for a total of **49 candidate features**.

| Feature family | Number | Examples / interpretation |
|---|---:|---|
| Amino acid composition | 20 | Relative frequencies of the 20 canonical residues in the first `n` amino acids |
| Basic hydrophobicity | 2 | Maximum and mean five-residue Kyte–Doolittle window scores over the first 40 residues |
| N-terminal charge | 4 | Positive charge count and net-charge proxy in residues 1–5; positive fraction and first positive position in residues 1–10 |
| Hydrophobic core | 5 | Window-score SD, peak position, longest hydrophobic run, high-window fraction, contiguous peak width |
| Regional composition | 12 | Hydrophobic, positive, negative, and small-residue fractions in positions 1–5, 6–17, and 18–22 |
| Cleavage-region motifs | 2 | Count and first position of a candidate small-neutral-residue motif in the N-terminal scan |
| TM-like properties | 4 | Strongest 19-residue hydrophobic-window score and position in the first 60 residues; downstream polarity; downstream-region availability |
| **Total** | **49** | |

**Implementation details:**

- `n` is the median annotated signal-peptide cleavage position among **positive proteins in the relevant training partition**; it is recomputed within each CV training fold. Its value for the complete training set was **22**.
- Five-residue hydrophobicity windows containing residues absent from the Kyte–Doolittle lookup are skipped.
- TM-like candidate windows are identified in the first 60 amino acids, but downstream polarity is calculated from the **full protein sequence** after the selected window. When no downstream residues exist, polarity is encoded as `0.0` together with `post_region_available = 0`; otherwise the availability flag is `1`.
- The regional composition positions were fixed when the descriptors were developed. Their design and the subsequent correlation inspection are exploratory feature-engineering steps, separate from the fold-local RF rankings used in CV.
- The feature definitions are **hand-crafted predictive descriptors**; they are not experimentally validated mechanistic annotations.

### Feature quality control

All 8,147 training proteins produced 49 finite numerical features:

| QC check | Result |
|---|---:|
| Feature matrix size | 8,147 × 49 |
| Extraction failures | 0 |
| Missing values | 0 |
| Infinite values | 0 |
| Constant features | 0 |
| Feature pairs with absolute Pearson correlation > 0.90 | 2 |

The highly correlated pairs were:

- `n_positive_count` vs. `early_positive_fraction`: **r = 1.000** (the latter is the former divided by five for sequences with at least five residues).
- `hydro_high_window_fraction` vs. `hydro_peak_width`: **r ≈ 0.914**.

These analyses are descriptive; **feature selection for validation was done using training folds only**. Features were not dropped globally based on full-training correlations before CV.

## Modeling protocol

### Primary experiment: nested cross-validation

The primary experiment followed the predefined five folds:

1. Hold out one fold as the **outer test**; use the other four for the outer-training pool.
2. Perform four inner folds, rotating an **inner validation** fold among the outer-training folds.
3. Within each inner-training partition, calculate `n`, extract all 49 descriptors, and fit a **500-tree Random Forest** (`random_state=42`).
4. Rank features by `feature_importances_` and select the top `k` descriptors.
5. Fit `StandardScaler` **only on the selected inner-training features**, then transform inner-validation features with that fitted scaler.
6. Fit an `SVC(kernel='rbf')` for every candidate parameter combination and calculate inner-validation **Matthews correlation coefficient (MCC)**.
7. Average MCC across the four inner folds for each configuration; select the highest mean MCC.
8. Refit the RF ranking, scaler, and SVM on the **complete outer-training set** with the selected configuration; evaluate on the untouched outer test fold.

The professor-specified search grid was:

| Parameter | Candidates |
|---|---|
| Number of selected features, `k` | `12, 24, 49` (integer division of 49 into D/4, D/2, D) |
| `C` | `1, 4, 16` |
| `gamma` | `0.5/k`, `1/k`, `2/k` |

This gives **27 configurations**, **540 inner SVM fits** (5 outer × 4 inner × 27), and five outer SVM refits. RF training and scaling were performed within the appropriate training partitions to avoid validation/test leakage.

### Supplementary feature-count experiment

An exploratory second nested-CV run expanded `k` to:

`2, 4, 8, 12, 16, 24, 32, 40, 49`

The `C` and `gamma` search remained unchanged, yielding **1,620 inner SVM fits**. This follow-up was performed after inspecting results from the primary search, so its outer-fold outcomes are reported as **exploratory**, not as a fresh independent confirmation.

### Final model selection and refitting

After nested-CV evaluation, a separate five-fold CV search on the complete development set selected one configuration. The selected pipeline was then refitted on **all 8,147 training proteins**. The independent benchmark was not used to select features, parameters, or thresholds.

| Final setting | Value |
|---|---|
| Features | 49 |
| `C` | 4 |
| RBF `gamma` | `0.5 / 49 ≈ 0.01020408` |
| Final amino acid composition length `n` | 22 |
| RF estimators | 500 |
| RF random state | 42 |
| CV selection mean MCC | 0.8853 ± 0.0242 (five-fold SD; **selection score**, not independent test performance) |

Although the full RF ranking is retained for reproducibility, **all 49 features were selected** in the final model; this experiment therefore does **not** demonstrate that RF-based removal improves the final 49-feature model.

## Results

### Nested-CV outer-test MCC (primary experiment)

| Outer fold | Selected `k` | Selected `C` | Selected `gamma` | Outer-test MCC |
|---|---:|---:|---:|---:|
| 1 | 24 | 1 | 0.041667 | 0.864076 |
| 2 | 49 | 1 | 0.020408 | 0.895891 |
| 3 | 24 | 1 | 0.083333 | 0.840708 |
| 4 | 49 | 4 | 0.010204 | 0.911281 |
| 5 | 49 | 1 | 0.020408 | 0.876098 |

**Mean outer-test MCC = 0.877611 ± 0.027455 (sample SD across five folds).**

The exploratory expanded search produced a mean outer-test MCC of approximately **0.8771**. Its increased flexibility did not materially change the average performance. In exploratory inner-validation summaries, MCC increased from approximately **0.7817** at `k=2` to **0.8762** at `k=49`, with diminishing improvements after roughly 24 features. These are *selected inner-validation scores*, not independent test estimates for each feature count.

### Independent benchmark

| Metric | Value |
|---|---:|
| Accuracy | **0.974485** |
| Precision | **0.868996** |
| Recall | **0.900452** |
| F1-score | **0.884444** |
| MCC | **0.870282** |

Confusion matrix (rows = actual label; columns = predicted label):

| | Predicted negative | Predicted positive |
|---|---:|---:|
| **Actual negative** | TN = 1,787 | FP = 30 |
| **Actual positive** | FN = 22 | TP = 199 |

The model identified **199 of 221 positive benchmark proteins**, with **30 false positives** among 1,817 true negatives. Average precision (AP) is calculated and displayed by the PR-curve notebook cell; its numeric value is intentionally not reported here because it was not provided in the recorded results.

### Exploratory error analysis

The benchmark contained **30 false-positive** and **22 false-negative** proteins. N-terminal hydrophobicity summaries suggested that false positives tend to look similar to true positives in hydrophobic descriptors, whereas false negatives tend to have weaker hydrophobic descriptors than true positives. Examples:

| Descriptor (group mean) | TP | FN | TN | FP |
|---|---:|---:|---:|---:|
| Middle-region hydrophobic fraction | 0.699 | 0.519 | 0.328 | 0.669 |
| Maximum hydrophobicity | 3.430 | 2.863 | 1.949 | 3.293 |
| TM-like 19-residue score | 1.810 | 1.473 | 0.453 | 1.778 |
| Hydrophobic peak width | 9.010 | 5.182 | 1.635 | 8.367 |

These are **descriptive associations**, not proof of error causation. The analysis did not establish annotated transmembrane regions for specific false-positive proteins.

## Output files

The following **28 Stage 5 files** were exported from Google Colab (`/content/`).

### Feature engineering and QC

- `stage5_extended_features_qc.tsv` — complete QC feature matrix.
- `stage5_high_correlation_pairs.tsv` — high-correlation feature pairs.

### Random Forest analysis

- `stage5_rf_feature_importance_by_fold.tsv` — RF feature importances in five training partitions.
- `stage5_rf_feature_importance_summary.tsv` — across-fold mean and SD.
- `stage5_rf_feature_importance_stability.png` — across-fold importance figure.
- `stage5_rf_feature_importance_all_features.png` — single-fold exploratory ranking (not a primary result).
- `stage5_rf_feature_importance_exploratory.png` — single-fold exploratory top-feature ranking (not a primary result).

### Fitted pipeline and configuration

- `stage5_rf_final.joblib` — full-training fitted Random Forest.
- `stage5_scaler_final.joblib` — full-training fitted StandardScaler.
- `stage5_svm_final.joblib` — fitted final RBF-SVM.
- `stage5_selected_feature_indices.npy` — ordered selected feature-column indices.
- `stage5_svm_model_config.json` — final configuration, `n`, and ordered feature names.

### Cross-validation

- `stage5_svm_inner_cv_results.tsv` — 540 inner-validation evaluations, primary search.
- `stage5_svm_outer_cv_results.tsv` — five primary outer-fold results.
- `stage5_svm_extended_inner_cv_results.tsv` — 1,620 inner-validation evaluations, exploratory expanded search.
- `stage5_svm_extended_outer_cv_results.tsv` — five exploratory expanded-search outer-fold results.
- `stage5_svm_final_cv_results.tsv` — 135 full-training model-selection CV evaluations.
- `stage5_svm_final_cv_summary.tsv` — averaged final CV hyperparameter summary.
- `stage5_svm_nested_cv_mcc.png` — primary outer-fold MCC figure.
- `stage5_svm_performance_by_feature_count.tsv` — exploratory MCC by feature count.
- `stage5_svm_performance_vs_feature_count.png` — exploratory feature-count performance plot.

### Independent benchmark and error analysis

- `stage5_svm_benchmark_predictions.tsv` — accession-aligned true and predicted labels.
- `stage5_svm_benchmark_results.tsv` — benchmark metrics and confusion-matrix counts.
- `stage5_svm_benchmark_features_with_predictions.tsv` — benchmark descriptors with predictions and TP/TN/FP/FN group labels.
- `stage5_svm_benchmark_confusion_matrix.png` — confusion matrix.
- `stage5_svm_benchmark_pr_curve.png` — precision–recall curve.
- `stage5_svm_fp_fn_feature_distributions.png` — hydrophobicity descriptor boxplots by prediction category.
- `stage5_svm_fp_fn_feature_summary.tsv` — grouped descriptive feature statistics.

> **Distribution note:** The two single-fold exploratory RF importance plots are retained in the exported archive but are not recommended as primary scientific figures. The five-fold stability plot is preferable.

## Reproducing the analysis

1. Prepare the Stage 2/3 quality-controlled inputs (`training_with_cv_folds_qc.tsv`, `training_qc.fasta`, and benchmark positive/negative FASTA files), including the original `cv_fold` assignments.
2. Run the **Stage 5 Colab notebook in order**, which defines the full `kd` scale and all seven feature-extraction functions. The `.joblib` files **do not contain those feature-extraction functions**.
3. Confirm feature QC: **8,147 × 49**, no extraction failures, NaNs, or infinities.
4. Run primary nested CV with the professor-specified grid, optionally followed by the clearly labeled exploratory feature-count search.
5. Run full-training five-fold model selection; refit RF, scaler, and SVM on the complete training set.
6. Apply the exact same feature definitions and feature-column ordering to the benchmark. Use the **saved training-derived indices and scaler** to transform benchmark features, and call `svm.predict` / `svm.decision_function`. Do **not** call `.fit` on benchmark data.
7. Generate the tables and figures, and compare the accession-aligned benchmark predictions in Stage 6.

A minimal sketch for applying already fitted objects (after defining `extract_extended_features` and loading benchmark sequences) is:

```python
import joblib
import numpy as np

scaler = joblib.load("stage5_scaler_final.joblib")
svm = joblib.load("stage5_svm_final.joblib")
selected_indices = np.load("stage5_selected_feature_indices.npy")

# final_n = 22; benchmark_sequences must correspond exactly to benchmark IDs/labels.
X = np.array([extract_extended_features(seq, 22) for seq in benchmark_sequences])
X_scaled = scaler.transform(X[:, selected_indices])
benchmark_predictions = svm.predict(X_scaled)
benchmark_scores = svm.decision_function(X_scaled)
```

Install the Python packages used in the notebook as needed: `numpy`, `pandas`, `scipy`, `scikit-learn`, `matplotlib`, `biopython`, and `joblib`. **Record the tested versions from the original Colab environment** for exact reproducibility; a version-lock file was not among the 28 listed exports. Loading `.joblib` files from untrusted sources is unsafe, and scikit-learn does not guarantee model compatibility across versions.

## Interpretation and limitations

- The primary nested-CV mean is an estimate of the **model-selection procedure**, whereas the independent benchmark MCC evaluates the **single final fitted model**. These numbers should not be conflated.
- The classes are imbalanced; MCC, F1, precision, recall, the confusion matrix, and the PR curve are therefore more informative together than accuracy alone.
- Hand-crafted hydrophobicity/charge features may have difficulty separating atypical signal peptides from hydrophobic non-SP regions.
- RF impurity-based feature importance can be affected by correlated features; it does not demonstrate causal relevance or a feature's unique contribution to SVM performance.
- The expanded feature-count search was exploratory after initial results were examined. Interpret its results accordingly.
- Some feature definitions and descriptive analyses were developed with access to the full development dataset. Report this honestly; fold-local fitting prevents leakage during CV model fitting but does not erase potential exploratory design bias.
- Benchmark accession overlap alone does not exclude exact-sequence duplicates under different identifiers or homologous sequences. Further sequence/homology audits would strengthen the generalization claim.
- Errors were grouped by predicted versus true labels, but a targeted annotation audit of their transmembrane regions has **not** been completed.
- The model predicts **protein-level signal peptide presence**, not a cleavage-site position.

## Next stage

**Stage 6 — Paired comparison of von Heijne PSWM and RBF-SVM** on the same independent benchmark, with aligned accessions, classification metrics, agreement/disagreement analyses, and paired statistical assessments.
