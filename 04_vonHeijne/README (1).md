# Stage 4 — Signal Peptide Prediction Using the von Heijne Method

This stage of the **KIANA_LAB** signal peptide prediction project implements a position-specific weight matrix (PSWM) based on the von Heijne approach. It evaluates whether the N-terminal sequence of a protein contains a signal peptide (SP), using a cleavage-site motif learned from annotated positive training proteins.

The workflow includes a predefined five-run cross-validation procedure, threshold selection on validation data, an untouched independent benchmark evaluation, biological interpretation of the learned weights, and reproducible result exports.

## 1. Objectives

- Construct a cleavage-site PSWM using annotated signal peptide proteins.
- Score proteins by scanning overlapping windows within their first 90 residues.
- Select classification thresholds using validation data only.
- Evaluate predictive performance across five predefined training/validation/test splits.
- Train a final PSWM on the complete, quality-controlled training dataset and evaluate it once on an independent benchmark.
- Inspect learned cleavage-site preferences, including the von Heijne **−3/−1 rule**.

## 2. Input data and quality control

The stage uses datasets prepared in earlier project stages; it **does not** reconstruct the original dataset splits.

| Input file | Purpose |
| --- | --- |
| `training_qc.fasta` | Sequences for the quality-controlled training set |
| `training_with_cv_folds_qc.tsv` | Training accessions, binary labels, cleavage-site annotations, and predefined CV fold assignments |
| `benchmark.fasta` | Independent benchmark protein sequences |
| `positive_benchmark.tsv` | Metadata/identifiers for positive benchmark proteins |
| `negative_benchmark.tsv` | Metadata/identifiers for negative benchmark proteins |

### Dataset sizes

| Dataset | Positive | Negative | Total |
| --- | ---: | ---: | ---: |
| Quality-controlled training | 882 | 7,265 | 8,147 |
| Independent benchmark | 221 | 1,817 | 2,038 |

Before model evaluation, the pipeline checks that FASTA and metadata accession sets match, identifiers are unique, and training and benchmark accessions do not overlap.

### Earlier-stage exclusion: `P02809`

Accession **`P02809`** was excluded during Stage 3 quality control because its signal-peptide annotation was considered ambiguous for this dataset. The corrected CV-assignment file, `training_with_cv_folds_qc.tsv`, was produced by removing this accession from the original Stage 2 assignment table. **All other fold assignments were preserved.** The training FASTA and metadata used here correspond to the same corrected set of 8,147 proteins.

### Non-standard amino acid: `Q50KB1`

The positive protein **`Q50KB1`** contains **selenocysteine (`U`) at sequence position 47**. Its annotated cleavage position is 17, and the extracted 15-residue training window is `SLTLLCAAAGASAGA`, which contains only standard amino acids. Therefore, this protein was **retained** in the dataset.

During protein scoring, any scanned 15-residue window containing an amino acid outside the 20-character model alphabet is skipped; other valid windows from the same protein remain eligible. A protein with no valid 15-residue window causes an explicit error rather than silently receiving a fabricated score. All 882 positive training cleavage windows were checked for validity.

## 3. Method

### 3.1 Cleavage-site windows

For each positive protein in the current training split, extract one **15-amino-acid** window spanning positions **−13 through −1 and +1 through +2** relative to the annotated cleavage site. The implementation uses the existing annotation convention and Python slicing:

```python
window = sequence[cleavage_pos - 13 : cleavage_pos + 2]
```

All windows are aligned consistently, with a fixed amino-acid ordering:

```text
ACDEFGHIKLMNPQRSTVWY
```

### 3.2 Count matrix, pseudocounts, and probabilities

The count matrix has shape **20 × 15** (amino acids × relative positions). A pseudocount of **1** is added to every cell, followed by column-wise normalization:

\[
P(a,j) = \frac{C(a,j) + 1}{N + 20}
\]

where `N` is the number of positive training windows in the current fit. Each column of the resulting position-specific probability matrix (PSPM) sums to 1.

### 3.3 Position-specific log-odds weights

The PSWM compares the probability at each cleavage-site position with a **fixed SwissProt background amino-acid distribution**:

\[
W(a,j) = \ln\left(\frac{P(a,j)}{Q(a)}\right)
\]

- `P(a,j)` is the estimated probability of amino acid `a` at position `j`.
- `Q(a)` is the normalized SwissProt background probability for amino acid `a`.
- `ln` is the **natural logarithm**, not log base 2.

The source frequencies are provided as percentages in the notebook and normalized by their sum (99.89 due to rounding):

| AA | % | AA | % | AA | % | AA | % |
| --- | ---: | --- | ---: | --- | ---: | --- | ---: |
| A | 8.25 | Q | 3.93 | L | 9.64 | S | 6.66 |
| R | 5.52 | E | 6.71 | K | 5.79 | T | 5.36 |
| N | 4.06 | G | 7.07 | M | 2.41 | W | 1.10 |
| D | 5.46 | H | 2.27 | F | 3.86 | Y | 2.92 |
| C | 1.38 | I | 5.90 | P | 4.75 | V | 6.85 |

### 3.4 Protein scoring

For each protein, the model scans all complete, overlapping **15-residue windows within the first 90 N-terminal residues**. The score of a valid window is the sum of its 15 PSWM weights:

\[
S(\mathrm{window}) = \sum_{j=1}^{15} W(a_j,j)
\]

The **maximum** valid window score is the protein score. The predicted label is 1 (SP) if its score is greater than or equal to the selected threshold, otherwise 0 (non-SP).

## 4. Predefined cross-validation protocol

Five runs use three folds for PSWM training, one for threshold selection, and one for testing. The split is **not** a standard train-on-four-folds/test-on-one-fold procedure.

| Run | Training folds | Validation fold | Test fold |
| ---: | --- | ---: | ---: |
| 1 | 3, 4, 5 | 2 | 1 |
| 2 | 1, 4, 5 | 3 | 2 |
| 3 | 1, 2, 5 | 4 | 3 |
| 4 | 1, 2, 3 | 5 | 4 |
| 5 | 2, 3, 4 | 1 | 5 |

For every run:

1. Build a new PSWM **only** from positive proteins in the training folds.
2. Score the validation fold and calculate its precision–recall curve.
3. Choose the validation threshold that maximizes **F1**.
4. Apply that fixed threshold to the untouched test fold.
5. Record accuracy, precision, recall, F1, MCC, and the chosen threshold.

Metrics are summarized as the **mean ± standard error of the mean (SEM)** over the five test folds. SEM is computed using the sample standard deviation (`ddof=1`) divided by the square root of five.

### Cross-validation results

| Metric | Mean | SEM |
| --- | ---: | ---: |
| Accuracy | 0.936787 | 0.002651 |
| Precision | 0.699333 | 0.023971 |
| Recall | 0.748286 | 0.029483 |
| F1-score | **0.719242** | **0.006411** |
| MCC | **0.686653** | **0.006833** |

| Run | Accuracy | Precision | Recall | F1 | MCC | Validation threshold |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.933129 | 0.657407 | 0.802260 | 0.722646 | 0.689444 | 5.820057 |
| 2 | 0.936196 | 0.706215 | 0.706215 | 0.706215 | 0.670427 | 6.334034 |
| 3 | 0.944138 | 0.740113 | 0.744318 | 0.742210 | 0.710888 | 6.293627 |
| 4 | 0.929405 | 0.633188 | 0.823864 | 0.716049 | 0.684173 | 5.847596 |
| 5 | 0.941068 | 0.759740 | 0.664773 | 0.709091 | 0.678333 | 6.949250 |

## 5. Final model and independent benchmark

After CV, the final PSWM was fit using the **882 positive proteins in the complete, quality-controlled training set**. The classification threshold was fixed **before** independent benchmark evaluation to the **median of the five validation-selected thresholds**:

```text
Final threshold ≈ 6.293627
```

The median is a documented project-specific choice; it is not an intrinsic requirement of the von Heijne method. Because the final PSWM is trained with more examples than the individual CV models, its score distribution can differ. **No threshold adjustment or model selection was performed using benchmark labels.**

### Independent benchmark results

| Metric | Score |
| --- | ---: |
| Accuracy | 0.932287 |
| Precision | 0.670782 |
| Recall | 0.737557 |
| F1-score | **0.702586** |
| MCC | **0.665430** |

Confusion matrix, with rows = actual class and columns = predicted class:

| | Predicted non-SP | Predicted SP |
| --- | ---: | ---: |
| **Actual non-SP** | 1,737 (TN) | 80 (FP) |
| **Actual SP** | 58 (FN) | 163 (TP) |

Benchmark performance is modestly below the CV mean. This is a **descriptive comparison**, not a statistical test; the CV test folds and benchmark are evaluated with different fitted PSWMs.

## 6. Biological interpretation

The final PSWM heatmap supports a qualitative check of the von Heijne **−3/−1 cleavage-site preference**. The highest positive log-odds weights at these positions were:

| Relative position | Three highest-weighted residues |
| --- | --- |
| −3 | C (1.55), A (1.23), V (1.13) |
| −1 | A (1.78), G (1.01), C (0.91) |

The strong alanine preference at −1 and enrichment of relatively small residues are consistent with the expected cleavage-site motif. Weights describe **enrichment relative to the SwissProt background**, not absolute probabilities.

## 7. Output files

The Colab notebook exports files to `von_heijne_results/`:

```text
von_heijne_results/
├── von_heijne_cv_results.tsv
├── von_heijne_cv_summary.tsv
├── von_heijne_benchmark_results.tsv
├── von_heijne_final_pswm.tsv
├── von_heijne_model_config.json
├── von_heijne_pswm_heatmap.png
├── von_heijne_validation_pr_curves.png
├── von_heijne_cv_vs_benchmark.png
└── von_heijne_benchmark_confusion_matrix.png
```

| Artifact | Description |
| --- | --- |
| `von_heijne_cv_results.tsv` | Per-run CV metrics and validation thresholds |
| `von_heijne_cv_summary.tsv` | Five-run mean and SEM for each metric |
| `von_heijne_benchmark_results.tsv` | Independent benchmark metrics, fixed threshold, and confusion counts |
| `von_heijne_final_pswm.tsv` | Final 20 × 15 log-odds matrix with amino-acid and position labels |
| `von_heijne_model_config.json` | Amino-acid alphabet, scan and window settings, pseudocount, log base, threshold, and data-handling metadata |
| `von_heijne_pswm_heatmap.png` | Final PSWM heatmap |
| `von_heijne_validation_pr_curves.png` | Five validation precision–recall curves, marking the maximum-F1 operating points |
| `von_heijne_cv_vs_benchmark.png` | CV mean ± SEM compared with independent benchmark performance |
| `von_heijne_benchmark_confusion_matrix.png` | Independent benchmark confusion matrix |

**Note:** `model_config.json` records the background source name. Exact reconstruction of the weights also requires the numerical frequency table supplied above (and in the notebook); do not infer the percentages from the source name alone.

## 8. Reproducing the analysis

1. Open the Stage 4 Google Colab notebook (for example, `04_von_Heijne_SP_Prediction.ipynb`).
2. Provide the five input files listed in Section 2 using the paths expected by the notebook, typically under `/content/`.
3. Ensure Python packages for the analysis are available: `numpy`, `pandas`, `biopython`, `scikit-learn`, `matplotlib`, and `seaborn`.
4. Define the output directory **before** any export or figure-saving cell:

   ```python
   import os
   output_dir = '/content/von_heijne_results'
   os.makedirs(output_dir, exist_ok=True)
   ```

5. Run the notebook **from top to bottom**, using the finalized `score_dataset(dataset_df, pswm, aa_to_index, sequences)` signature consistently for training/CV and benchmark scoring. Avoid keeping older duplicate function definitions.
6. Verify the output counts, CV summary, fixed benchmark threshold, and benchmark confusion matrix against the tables in this README.
7. Export or download the `von_heijne_results/` folder as a ZIP archive.

### Reproducibility and leakage safeguards

- The predefined folds are never reshuffled or regenerated.
- Within CV, PSWM construction uses **training-fold positive examples only**.
- Threshold optimization uses **validation labels only**; test labels are used only for reporting.
- Independent benchmark sequences and labels are excluded from fitting and threshold selection.
- The finalized scoring function explicitly handles non-standard amino acids by skipping invalid windows.
- The FASTA sequence dictionary and metadata accession sets must match before scoring.
- `final_pswm` and `final_threshold` are exported so the evaluated decision rule is auditable.

## 9. Scope and limitations

- This is a **classical sequence-motif baseline**, not a protein language model or structure-aware predictor.
- The trained PSWM uses the cleavage-site annotations of positive training sequences; it predicts **SP presence**, not an independently evaluated cleavage-site coordinate.
- The independent benchmark was evaluated with a final PSWM fitted on all training positives and a median threshold drawn from smaller CV models. This transfer may not be perfectly calibrated.
- The five-run SEM measures run-to-run variability of the CV estimates; it should not be interpreted as a benchmark confidence interval.
- Skipping non-standard-amino-acid windows preserves usable sequence information but is a modeling choice that should remain documented.

## 10. Project status

Stage 4 modeling, five-run cross-validation, independent benchmark evaluation, biological interpretation, and output export were completed. Final notebook cleanup and top-to-bottom execution verification are separate release checks; they should be completed before declaring the published notebook fully reproducible.
