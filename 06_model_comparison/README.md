# Stage 6 · Signal peptide model comparison

Stage 6 compares the Stage 4 von Heijne position-specific weight matrix (PSWM) and the Stage 5 RBF-SVM on the same independent benchmark. The RBF-SVM correctly classified **1,986 of 2,038 proteins**, compared with **1,900** for the PSWM. Both precision and recall improved. Nine benchmark positives were detected exclusively by the PSWM.

## What was evaluated

The benchmark contained **221 positives and 1,817 negatives**. Predictions were paired by unique protein accession and checked against the reference labels. Both models made one binary decision per protein. The cleavage-site-oriented PSWM used its maximum scan score and the fixed Stage 4 threshold of 6.293627. The protein-level SVM used the fitted Stage 5 model with 49 features, C = 4 and gamma = 0.5/49. Stage 6 uses their saved predictions and continuous scores. Model fitting and threshold selection belong to the training stages.

## Independent benchmark performance

| Measure | von Heijne PSWM | RBF-SVM |
|---|---:|---:|
| Accuracy | 0.9323 | 0.9745 |
| Precision | 0.6708 | 0.8690 |
| Recall | 0.7376 | 0.9005 |
| F1 | 0.7026 | 0.8844 |
| Matthews correlation coefficient (MCC) | 0.6654 | 0.8703 |
| Average precision (AP) | 0.7845 | 0.9347 |
| TP / FN | 163 / 58 | 199 / 22 |
| TN / FP | 1,737 / 80 | 1,787 / 30 |

Both models were correct on 1,871 proteins and both were wrong on 23. Of the 144 discordant predictions, **115 favoured the SVM and 29 favoured the PSWM** (exact McNemar p = 2.55 × 10⁻¹³). Continuous scores were used for the precision–recall curves and AP. Paired bootstrap intervals used 2,000 replicates.

| SVM minus PSWM | Difference | Paired 95% bootstrap CI |
|---|---:|---:|
| MCC | +0.2049 | 0.1534 to 0.2574 |
| F1 | +0.1819 | 0.1363 to 0.2288 |
| AP | +0.1503 | 0.1041 to 0.1962 |

## Exploratory error analysis

- **N-terminal transmembrane (TM) annotations.** Among benchmark negatives, 180 had a recorded N-terminal TM annotation. The PSWM misclassified 39 of these proteins and the SVM misclassified 14 (paired McNemar p = 0.000170). TM annotations were enriched among false positives relative to true negatives for both models (odds ratios 10.77 and 8.54, respectively).
- **PSWM cleavage-site composition.** Sequence logos compared annotated cleavage windows from 882 training positives, 163 benchmark true positives and 58 benchmark false negatives. Alanine was less frequent in missed than detected positives at −3 (13.79% versus 31.29%, adjusted q = 0.009548) and −1 (34.48% versus 61.35%, q = 0.001318). These observations concern the annotated cleavage site. The protein-level evaluation does not measure cleavage-site localisation accuracy.
- **SVM false negatives.** Median annotated signal peptide length was 25 residues in the 22 missed positives and 22 in the 199 detected positives (two-sided Mann–Whitney p = 0.00653). Following an initial four-feature inspection, the notebook tested all 49 inputs with Benjamini–Hochberg correction. Thirteen met q < 0.05. Missed positives had narrower hydrophobic peaks (median 4 versus 9 windows), shorter hydrophobic runs (4 versus 6 residues) and later peaks (median position 15.5 versus 9). Leucine was the only significant residue in the separate 20-amino-acid comparison and remained significant across all 49 tests. These are associations with prediction outcomes, not estimates of individual features’ contributions to performance.
- **Shared and model-specific errors.** The 23 shared errors comprised 10 false positives (five TM-annotated) and 13 false negatives. Among all 221 positives, 154 were detected by both methods, 45 only by the SVM and nine only by the PSWM. The nine detected only by the PSWM had a median signal peptide length of 33 residues, compared with 23 for the 13 missed by both models.
- **Taxonomy.** The benchmark contained 1,139 metazoan, 529 fungal, 318 plant and 52 other proteins. Among four global tests of taxonomic group and error status, only PSWM false-positive status met the FDR threshold (q = 0.000049). Its observed false-positive rates were 5.85% in Metazoa, 0.99% in Fungi, 5.76% in Plants and 2.22% in Other. The notebook also reports TM-stratified rates, species-level errors and signal peptide lengths and compositions by group. For example, plant signal peptides averaged 16.83% leucine versus 23.23% in Metazoa. These subgroup estimates describe the sampled organisms. Other contained just seven positives.

## Reproducing the notebook in Google Colab

1. Place the input files below in the Colab runtime under `/content/`, or adapt the input paths to your project directory.
2. Run the setup and accession-alignment cells first. The expected checkpoint is **2,038 unique matched accessions**, identical labels and a positive/negative split of **221/1,817**.
3. Run the paired performance and bootstrap cells, then the biological and taxonomic analyses. Preserve the accession mapping when joining SVM decision scores, features and annotations.
4. Save the executed notebook and export the TSV tables and 300-dpi PNG figures before closing the runtime.

The analysis uses Python, NumPy, pandas, Matplotlib, scikit-learn, SciPy, statsmodels, Biopython and Logomaker.

| Inputs | Files |
|---|---|
| Stage 4 predictions, scores and model reference | `von_heijne_benchmark_predictions.tsv`, `von_heijne_benchmark_results.tsv`, `von_heijne_final_pswm.tsv`, `von_heijne_model_config.json` |
| Stage 5 benchmark predictions, features and continuous scores | `stage5_svm_benchmark_predictions.tsv`, `stage5_svm_benchmark_results.tsv`, `stage5_svm_benchmark_features_with_predictions.tsv`, `stage5_svm_benchmark_decision_scores.tsv` |
| Benchmark sequences and annotations | `positive_benchmark.fasta`, `negative_benchmark.fasta`, `positive_benchmark.tsv`, `negative_benchmark.tsv` |
| Training-positive references for exploratory analyses | `positive_train_qc.fasta`, `positive_train_qc.tsv`, `stage5_training_positive_features.tsv` |

## Where to find the results

Paths below are relative to the notebook output directory. The table lists selected exports.

| Question | Output |
|---|---|
| Which proteins did each model classify correctly? | `comparison_df.tsv`, `agreement_summary.tsv` |
| How do their confusion matrices and metrics compare? | `stage6_final_figures/stage6_confusion_matrix_comparison.png`, `stage6_final_figures/stage6_model_performance_comparison.tsv` |
| How uncertain are the paired differences? | `stage6_mcnemar_results.tsv`, `stage6_paired_bootstrap_ci.tsv`, `stage6_paired_bootstrap_replicates.tsv` |
| How do precision and recall vary across thresholds? | `stage6_pr_curve_comparison.png`, `stage6_pr_comparison_results.tsv` |
| Which errors involve TM annotations or both models? | `stage6_tm_fp_tn_comparison.tsv`, `stage6_tm_mcnemar_results.tsv`, `stage6_shared_fp_tm.tsv`, `stage6_shared_fn_metadata.tsv` |
| How do SVM error-group features and lengths differ? | `stage6_svm_feature_comparison_heatmap.png`, `stage6_svm_feature_means.tsv`, `stage6_svm_sp_length_summary.tsv` |
| Where are the taxonomic results? | `stage6_taxonomic_error_rates.tsv`, `stage6_species_error_rates.tsv`, `stage6_tm_stratified_taxonomic_comparison.png` |
