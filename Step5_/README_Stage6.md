# KIANA_LAB — Stage 6: Comparison of Signal Peptide Prediction Methods

## Overview

Stage 6 compares two signal peptide (SP) prediction approaches developed in previous stages of KIANA_LAB:

1. **von Heijne position-specific weight matrix (PSWM)** — a cleavage-site-oriented method that scores 15-residue candidate windows in the N-terminal region.
2. **Random Forest feature ranking + radial-basis-function support vector machine (RBF-SVM)** — a protein-level binary classifier using 49 biologically motivated N-terminal features.

Both models were evaluated on the **same independent hold-out benchmark**, with **2,038 proteins (221 SP-positive and 1,817 SP-negative)**. Stage 6 uses the saved final models' benchmark predictions and scores; **no model was retrained or tuned using the benchmark**.

The goals are to compare predictive performance, identify overlapping and model-specific errors, investigate biological characteristics of false positives and false negatives, examine taxonomic error patterns, and quantify uncertainty in paired performance differences.

## 1. Data provenance and comparison integrity

- Training set: **8,147 proteins** (including **882 SP-positive** training proteins).
- Independent benchmark: **2,038 proteins** (221 positive, 1,817 negative).
- Both benchmark prediction tables were matched by **UniProt accession**, rather than relying on row order.
- All **2,038 accession IDs** matched; there were **no duplicates**; and true labels agreed for every protein.
- Model predictions were checked against the confusion matrices reported in Stages 4 and 5.
- The von Heijne accession-level prediction table was exported from the existing Stage 4 benchmarking workflow, including the saved `pswm_score`. The SVM decision scores were exported from the existing Stage 5 final benchmarking workflow using `svm_final.decision_function(X_benchmark_scaled)` and their original accession order. Neither step involved refitting the model.

**Important:** The two methods have different prediction targets/representations: the PSWM is based on cleavage-site sequence patterns (scanning candidate windows in the first 90 residues), while the SVM produces a protein-level SP/non-SP prediction. The comparison is valid as a **protein-level binary classification benchmark**, but should not be interpreted as a comparison of cleavage-site localization accuracy.

## 2. Independent benchmark performance

| Metric | von Heijne PSWM | RBF-SVM |
|:--|--:|--:|
| Accuracy | 0.932287 | **0.974485** |
| Precision | 0.670782 | **0.868996** |
| Recall | 0.737557 | **0.900452** |
| F1 | 0.702586 | **0.884444** |
| MCC | 0.665430 | **0.870282** |
| Average precision (AP) | 0.784476 | **0.934742** |
| True negatives (TN) | 1,737 | 1,787 |
| False positives (FP) | 80 | 30 |
| False negatives (FN) | 58 | 22 |
| True positives (TP) | 163 | 199 |

The SVM performed better on this independent benchmark across the reported classification metrics and the threshold-independent average precision measure. AP summarizes the precision–recall ranking across thresholds; it is **not** the same measure as F1 at the fixed decision threshold.

### Agreement between models

| Paired outcome | Proteins |
|:--|--:|
| Both correct | 1,871 |
| Both wrong | 23 |
| Only von Heijne correct | 29 |
| Only SVM correct | 115 |
| **Total** | **2,038** |

The exact paired **McNemar test** on correctness gave **p = 2.554536552562813 × 10⁻¹³**. This tests asymmetry between discordant correctness outcomes (29 vs. 115); it does **not** directly test the numerical difference in MCC, F1, or AP.

### Paired bootstrap uncertainty

Using **2,000 stratified paired bootstrap resamples** (NumPy random seed `42`), with both models evaluated on the same resampled accession indices and with positive/negative group sizes preserved:

| Difference (SVM − PSWM) | Observed | 95% percentile bootstrap interval |
|:--|--:|:--|
| MCC | +0.204853 | [0.153391, 0.257440] |
| F1 | +0.181858 | [0.136315, 0.228787] |
| AP | +0.150266 | [0.104072, 0.196223] |

All three intervals are above zero. These intervals quantify **benchmark sampling uncertainty conditional on the observed class composition**; they do not capture variability from retraining models, alternate data construction, or an entirely different external benchmark. The bootstrap and subgroup statistical analyses should be interpreted with their assumptions and exploratory nature in mind.

## 3. Biological error analysis

### 3.1 False positives and N-terminal transmembrane helices

The negative benchmark metadata includes `n_terminal_tm`, indicating whether a transmembrane (TM) segment is **annotated within the first 90 residues**. The hypothesized source of confusion is the hydrophobic similarity between signal peptide h-regions and N-terminal TM helices.

| Quantity | von Heijne | SVM |
|:--|--:|--:|
| Total false positives | 80 | 30 |
| FP with annotated N-terminal TM | 39 | 14 |
| TM among FP | 48.75% | 46.67% |
| TM among TN | 141/1,737 = 8.12% | 166/1,787 = 9.29% |
| Fisher enrichment odds ratio | 10.766995 | 8.544428 |
| One-sided Fisher exact p-value | 4.582636 × 10⁻²⁰ | 1.893781 × 10⁻⁷ |

Among the **180 benchmark-negative proteins with an annotated N-terminal TM region**, TM-subgroup false-positive rates were **39/180 = 21.67%** for von Heijne and **14/180 = 7.78%** for SVM.

The TM-subgroup paired correctness table was:

| | SVM correct | SVM wrong |
|:--|--:|--:|
| von Heijne correct | 132 | 9 |
| von Heijne wrong | 34 | 5 |

The exploratory exact McNemar test on this subgroup gave **p = 0.00017015517460094998**. TM annotation is strongly **associated with** false-positive status in both models, and the SVM has fewer errors within this subgroup. These results do **not** establish that TM regions *cause* individual errors or that a specific SVM feature explains the improvement. Lack of a TM annotation must not be equated with proven absence of TM helices.

### 3.2 von Heijne false negatives: cleavage-site composition

- **58** benchmark-positive proteins were missed by von Heijne.
- All 58 had available annotated cleavage positions (`cleavage_pos`).
- Fifteen-residue sequence windows were extracted around the **annotated**, not predicted, cleavage site, at positions **−13 through −1 and +1 through +2** (the peptide bond is between −1 and +1).
- A false-negative sequence logo and a reference logo from **882 training-positive** proteins were generated using amino acid **frequencies**.

The comparison suggests descriptive differences in cleavage-site sequence composition, including positions near the cleavage boundary. It should not be taken as evidence for a statistically confirmed residue-specific shift without dedicated quantitative testing. The window extraction assumes `cleavage_pos` refers to the last signal-peptide residue in 1-based indexing, consistent with the Stage 4 annotation convention.

### 3.3 SVM false negatives: biological features

The SVM had **22 false negatives** and **199 true positives** among benchmark-positive proteins. The comparison used original **unscaled** values of the same 49 biological features for:

- 882 training positives;
- 199 benchmark true positives;
- 22 benchmark false negatives.

The training feature matrix was exported from `X_train_full`, formed from `extract_extended_features(sequence, final_n)` **before** `StandardScaler`. The feature-extraction window `final_n` was determined from training-positive annotated cleavage positions, not the benchmark.

**Annotated signal peptide lengths** (`cleavage_pos`, amino acids):

| Group | n | Mean | Median | SD | Min | Max |
|:--|--:|--:|--:|--:|--:|--:|
| Training positives | 882 | 22.97 | 22 | 6.09 | 14 | 83 |
| Benchmark SVM true positives | 199 | 22.41 | 22 | 4.41 | 15 | 35 |
| Benchmark SVM false negatives | 22 | 27.86 | 25 | 11.06 | 14 | 64 |

The SVM false negatives had longer and more variable annotated SP lengths descriptively. Mean N-terminal amino acid frequencies and the 49-feature heatmap also suggest differences in leucine frequency, hydrophobic-core descriptors, and regional charge composition. Those observations are **exploratory**: the heatmap uses feature mean differences divided by the *training-positive* standard deviation, not hypothesis-test statistics, and it cannot establish causal contributions of individual features. A feature constant in training positives may be excluded from that standardized heatmap without being excluded from the fitted classifier.

## 4. Taxonomic error profiles

Benchmark kingdom counts were **Metazoa 1,139; Fungi 529; Plants 318; Other 52**. FPR uses the number of actual negatives as denominator, and FNR uses the number of actual positives.

| Kingdom | von Heijne FPR | SVM FPR | von Heijne FNR | SVM FNR |
|:--|--:|--:|--:|--:|
| Fungi | 0.99% | 0.80% | 19.23% | 7.69% |
| Metazoa | 5.85% | 2.16% | 26.67% | 9.70% |
| Plants | 5.76% | 1.36% | 30.43% | 4.35% |
| Other | 2.22% | 2.22% | 28.57% | 42.86% |

The **Other** group contains just **7 benchmark positives**, making its FNR especially unstable. The species metadata spans **162 species**, but only **11** have at least 20 benchmark proteins. The species FPR plot is restricted to species with **at least 20 negatives**; the TSV retains all species, including sparse groups. Species FNR is undefined (stored as missing) for species without positive examples. No species-specific inferential or multiple-testing-adjusted conclusions are claimed.

## 5. Output files

The Stage 6 run reported **36 output files**. Paths below are relative to the Stage 6 output archive/root; the original notebook wrote them under `/content/`.

### Main comparisons and uncertainty

| File | Content |
|:--|:--|
| `comparison_df.tsv` | Paired accession-level labels, predictions, correctness and scores (the final in-memory `comparison_df` includes the merged SVM score; re-export if that updated version is needed in the TSV) |
| `agreement_summary.tsv` | Four paired agreement groups |
| `stage6_mcnemar_results.tsv` | Overall exact McNemar result |
| `stage6_pr_curve_comparison.png` | Combined precision–recall curves (300 dpi) |
| `stage6_pr_comparison_results.tsv` | Average precision values |
| `stage6_vh_pr_curve_data.tsv` | von Heijne PR coordinates |
| `stage6_svm_pr_curve_data.tsv` | SVM PR coordinates |
| `stage6_paired_bootstrap_ci.tsv` | Observed differences and 95% bootstrap intervals |
| `stage6_paired_bootstrap_replicates.tsv` | 2,000 bootstrap replicates |
| `stage6_final_figures/stage6_model_performance_comparison.png` | Performance metric bar chart (300 dpi) |
| `stage6_final_figures/stage6_model_performance_comparison.tsv` | Performance metric table |
| `stage6_final_figures/stage6_confusion_matrix_comparison.png` | Side-by-side confusion matrices (300 dpi) |
| `stage6_final_figures/stage6_model_agreement_comparison.png` | Paired agreement plot (300 dpi) |
| `stage6_final_figures/stage6_model_agreement_summary.tsv` | Agreement counts |

### Biological error analyses

| File | Content |
|:--|:--|
| `stage6_vh_fp_predictions.tsv` | von Heijne false positives |
| `stage6_vh_fn_predictions.tsv` | von Heijne false negatives |
| `stage6_svm_fp_predictions.tsv` | SVM false positives |
| `stage6_svm_fn_predictions.tsv` | SVM false negatives |
| `stage6_tm_fp_tn_comparison.tsv` | TM prevalence among FP and TN |
| `stage6_tm_enrichment_results.tsv` | Fisher exact TM enrichment tests |
| `stage6_tm_mcnemar_results.tsv` | TM-subgroup McNemar test |
| `stage6_vh_fn_sequence_logo.png` | von Heijne FN cleavage-site logo (300 dpi) |
| `stage6_vh_fn_logo_matrix.tsv` | FN sequence-logo frequency matrix |
| `stage6_vh_training_vs_fn_sequence_logos.png` | Training-positive versus FN logos (300 dpi) |
| `stage6_vh_training_logo_matrix.tsv` | Training-positive sequence-logo frequency matrix |
| `stage6_svm_sp_length_comparison.png` | SP length boxplot (300 dpi) |
| `stage6_svm_sp_length_summary.tsv` | SP length descriptive statistics |
| `stage6_svm_aa_composition_comparison.png` | 20-amino-acid frequency comparison (300 dpi) |
| `stage6_svm_aa_composition_summary.tsv` | Mean amino acid frequencies |
| `stage6_svm_feature_comparison_heatmap.png` | Feature profile heatmap (300 dpi) |
| `stage6_svm_feature_means.tsv` | Raw groupwise feature means |
| `stage6_svm_feature_zscores.tsv` | Training-reference-standardized group means |

### Taxonomic analyses

| File | Content |
|:--|:--|
| `stage6_taxonomic_error_rates.tsv` | Kingdom-level TP/TN/FP/FN and FPR/FNR |
| `stage6_taxonomic_error_comparison.png` | Kingdom-level FPR/FNR chart (300 dpi) |
| `stage6_species_error_rates.tsv` | Species-level FP/FN counts and rates |
| `stage6_species_fpr_comparison.png` | Species FPR plot (300 dpi) |

## 6. Inputs required to reproduce the analysis

The Stage 6 notebook uses saved outputs and metadata from preceding stages. Key files include:

| Input | Origin / role |
|:--|:--|
| `von_heijne_benchmark_results.tsv` | Stage 4 fixed-threshold benchmark metrics |
| `von_heijne_benchmark_predictions.tsv` | Stage 4 accession-level predictions and `pswm_score` (exported for Stage 6) |
| `von_heijne_final_pswm.tsv`, `von_heijne_model_config.json` | Stage 4 PSWM and original settings |
| `stage5_svm_benchmark_results.tsv` | Stage 5 independent benchmark metrics |
| `stage5_svm_benchmark_predictions.tsv` | Stage 5 accession-level binary predictions |
| `stage5_svm_benchmark_features_with_predictions.tsv` | Stage 5 benchmark feature values and labels |
| `stage5_svm_benchmark_decision_scores.tsv` | Stage 5 accession-level continuous SVM scores (exported for Stage 6) |
| `stage5_training_positive_features.tsv` | Stage 5 original unscaled features for training positives (exported for Stage 6) |
| `positive_benchmark.fasta`, `negative_benchmark.fasta` | Benchmark protein sequences |
| `positive_benchmark.tsv`, `negative_benchmark.tsv` | Cleavage annotation and TM/taxonomic metadata (actual filenames should match the notebook) |
| `positive_train_qc.fasta`, `positive_train_qc.tsv` | 882 positive training sequences and cleavage-site annotations |

Some original stage outputs needed additional accession-level exports to support Stage 6. Reuse the **original saved predictions and parameter choices**, verify accession alignment, and do not run model selection on the independent benchmark.

## 7. Reproducibility workflow

1. Open the **Stage 6 Google Colab notebook** and mount/upload the above source files at the paths expected by the notebook (the original run used `/content/`).
2. Load the Stage 4 and 5 predictions and merge **one-to-one on `accession`**. Require 2,038 unique accessions and identical truth labels.
3. Validate both models' accession-level predictions against the reported benchmark confusion matrices.
4. Compute classification metrics, four agreement categories and exact McNemar test.
5. Join negative-protein TM annotations and evaluate FP/TN TM enrichment; report the exploratory TM-subgroup comparison separately.
6. Extract annotated cleavage-site windows for von Heijne FNs and training positives; produce frequency logos with consistent position conventions.
7. Compare SVM training-positive, benchmark-TP and benchmark-FN features, and annotated SP lengths.
8. Join taxonomy metadata and calculate kingdom- and species-level class-conditional error rates.
9. Align PSWM and SVM **continuous** scores by accession; compute combined PR curves and average precision.
10. Compute stratified paired bootstrap intervals using seed `42` and `2,000` replicates.
11. Export figures (`dpi=300`) and numerical TSVs, inspect them, and create an output ZIP.

**Python environment:** Google Colab / Python with NumPy, pandas, Matplotlib, scikit-learn, Biopython, SciPy, statsmodels and logomaker. Exact installed package versions were not recorded in the results shared here; for strict reproduction, save an environment snapshot (e.g. `pip freeze`) from the notebook runtime.

**Data availability:** Individual accession IDs and sequence/annotation files may carry their own source attribution and redistribution conditions. Cite the original UniProtKB metadata and describe the filtering and split strategy from Stages 1–3 when publishing the combined repository.

## 8. Limitations and interpretation boundaries

- This is a **single fixed independent benchmark**; results do not establish performance on every future species, data source or annotation protocol.
- There is a strong class imbalance: **221 positives versus 1,817 negatives**.
- von Heijne evaluates cleavage-site-oriented sequence patterns; SVM performs protein-level classification, so their biological assumptions and score scales differ.
- The fixed benchmark was **not used for retraining or hyperparameter selection**. Bootstrap resampling is a post hoc uncertainty analysis, not model validation or a new test set.
- TM annotations may be incomplete and do not directly establish why a particular protein was misclassified.
- Biological FN comparisons use unequal groups, including only **22 SVM FNs**; feature and logo differences are descriptive/exploratory.
- Multiple exploratory subgroup analyses were carried out without multiplicity adjustment; subgroup p-values should be interpreted accordingly.
- Better SVM performance does **not** prove that each engineered feature, RF ranking, or the specific choice `k=49` independently caused the improvement. That requires controlled ablation experiments with appropriate training-only model selection.
- Species with small positive or negative denominators give unstable subgroup error rates.

## 9. Potential next steps

- Test generalization on a **new, independently collected** evaluation dataset.
- Use a training-only ablation study to distinguish the contributions of feature families, RF ranking and kernel choice.
- Investigate challenging SP/TM boundary cases using additional curated protein topology annotations.
- Explore sequence embeddings/evolutionary profiles as new candidates, with all tuning confined to development data.
- Quantify residue-specific cleavage-site differences with prespecified, appropriately corrected tests, if warranted.

---

**Project:** KIANA_LAB · **Stage:** 6 — Model comparison and benchmarking analysis · **Status:** Analyses completed; repository integration/documentation in progress.
