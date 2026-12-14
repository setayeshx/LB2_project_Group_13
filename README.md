# Comparative Evaluation of the von Heijne Method and Support Vector Machines for Signal Peptide Prediction

**Laboratory of Bioinformatics 2 — Group 13**  
Department of Pharmacy and Biotechnology, University of Bologna, Italy

**Authors:** Xhenifer Halilaj, Brwa Karim, Setayesh Khalili and Kiana Moradiani

## 1. Project overview

Signal peptides (SPs) are N-terminal targeting sequences that direct newly synthesised proteins towards the secretory pathway. Their computational identification remains challenging because of sequence variability and physicochemical similarities with N-terminal transmembrane (TM) helices.

This project develops and compares two computational approaches for protein-level signal peptide classification in eukaryotes:

- **von Heijne method:** a classical position-specific weight matrix (PSWM) based on amino acid preferences surrounding annotated cleavage sites.
- **RBF-SVM:** a support vector machine with a radial basis function kernel, using biologically motivated sequence descriptors and Random Forest feature ranking.

Both models are evaluated on the same held-out benchmark. Statistical comparisons and biological error analyses investigate their predictive performance, complementary limitations and ability to distinguish signal peptides from N-terminal TM regions. Cleavage-site localisation accuracy is not independently evaluated.

## 2. Repository structure

| Directory | Description |
| --- | --- |
| [01_data_collection](01_data_collection/) | UniProtKB retrieval and positive/negative dataset construction |
| [02_data_preprocessing](02_data_preprocessing/) | Sequence clustering, dataset partitioning and cross-validation fold assignment |
| [03_data_analysis](03_data_analysis/) | Sequence quality control and biological characterisation |
| [04_vonHeijne](04_vonHeijne/) | PSWM construction, threshold optimisation and benchmark evaluation |
| [05_random_forest_svm](05_random_forest_svm/) | Feature engineering, Random Forest ranking, nested cross-validation and RBF-SVM evaluation |
| [06_model_comparison](06_model_comparison/) | Paired statistical comparison and biological and taxonomic error analyses |
| [Supplementary_Folder](Supplementary_Folder/) | Supplementary tables and supporting results |

Individual stage directories contain the corresponding notebooks and, where available, detailed documentation, inputs and exported outputs.

## 3. Dataset construction and preparation

Protein sequences and annotations were retrieved from reviewed UniProtKB/Swiss-Prot entries through the UniProt REST API. Only eukaryotic, non-fragment proteins with protein-level existence evidence and a minimum sequence length of 40 amino acids were retained.

- **Positive class:** proteins with experimentally supported signal peptide annotations (ECO:0000269), defined cleavage positions and signal peptide lengths of at least 14 residues. Non-cleaved and uncertain signal peptide annotations were excluded.
- **Negative class:** proteins without annotated signal peptides and with experimentally supported localisation in the cytosol, nucleus, mitochondrion, plastid, peroxisome or cell membrane. Proteins with annotated N-terminal TM regions were retained for evaluation of challenging negative examples.

The negative localisation criteria were applied directly through experimentally supported UniProt subcellular-localisation query terms (`cc_scl_term_exp`).

Sequence redundancy was reduced separately within each class using MMseqs2 connected-component clustering, with a minimum sequence identity of 30%, minimum coverage of 40%, coverage mode 0 and cluster mode 1. One representative per cluster was retained. The resulting sequences were partitioned into approximately 80% training and 20% benchmark data using random seed 42. Five stratified cross-validation folds were established within the training set.

Quality control excluded one positive training protein (P02809) because of excessive ambiguous residues within its annotated signal peptide.

### Final dataset

| Dataset | Positive | Negative | Total |
| --- | ---: | ---: | ---: |
| Preliminary filtered dataset | 2,957 | 20,974 | 23,931 |
| After redundancy reduction | 1,104 | 9,082 | 10,186 |
| Final training set | 882 | 7,265 | 8,147 |
| Held-out benchmark | 221 | 1,817 | 2,038 |
| **Final complete dataset** | **1,103** | **9,082** | **10,185** |

Signal peptide-positive proteins represent approximately 10.8% of the final dataset. The benchmark was excluded from model fitting and parameter optimisation.

Biological characterisation examined signal peptide lengths, amino acid composition, cleavage-site conservation, taxonomic representation and annotated N-terminal TM regions.

## 4. Computational methods

### 4.1. von Heijne position-specific weight matrix

The PSWM was constructed from aligned 15-residue windows surrounding experimentally annotated cleavage sites, spanning positions −13 to −1 and +1 to +2. Position-specific amino acid probabilities were estimated using a pseudocount of 1 and converted to natural-log odds weights relative to a fixed Swiss-Prot amino acid background distribution.

Each protein was scanned using complete overlapping 15-residue windows within its first 90 amino acids. Windows containing noncanonical residues were skipped. The maximum valid window score was used for protein-level classification.

Five predefined cross-validation runs used three folds for matrix construction, one for F1-based threshold selection and one for testing. The final matrix was fitted using all 882 positive training proteins, with the median validation-selected threshold of **6.293627** applied to the held-out benchmark.

### 4.2. Random Forest feature ranking and RBF-SVM

The SVM uses 49 sequence-derived descriptors:

| Feature family | Number |
| --- | ---: |
| Amino acid composition | 20 |
| Basic Kyte–Doolittle hydrophobicity | 2 |
| N-terminal charge | 4 |
| Hydrophobic core characteristics | 5 |
| Regional composition | 12 |
| Cleavage-region motifs | 2 |
| TM-like characteristics | 4 |
| **Total** | **49** |

The amino acid composition window length was derived from the median annotated signal peptide cleavage position within the relevant training partition (22 residues for the complete training set).

A 500-tree Random Forest ranked features using impurity-based importance. Feature ranking, scaling and SVM fitting were performed within the appropriate training partitions. Nested cross-validation used MCC to select the number of features and RBF-SVM hyperparameters.

The primary search evaluated `k = 12, 24, 49`, `C = 1, 4, 16` and `gamma = 0.5/k, 1/k, 2/k`. An exploratory expanded feature-count search investigated additional subset sizes.

The final model retained all 49 features, with `C = 4` and `gamma = 0.5/49` (approximately 0.010204). The final scaler and classifier were fitted on the complete quality-controlled training set.

## 5. Model performance

### Cross-validation

| Model | Mean test-fold MCC ± SD |
| --- | ---: |
| von Heijne PSWM | 0.687 ± 0.016 |
| RBF-SVM (nested outer CV) | 0.878 ± 0.027 |

The methods use different internal optimisation protocols; the common held-out benchmark provides the primary basis for comparison.

### Held-out benchmark

| Metric | von Heijne | RBF-SVM |
| --- | ---: | ---: |
| Accuracy | 0.932 | 0.974 |
| Precision | 0.671 | 0.869 |
| Recall | 0.738 | 0.900 |
| F1-score | 0.703 | 0.884 |
| Matthews correlation coefficient (MCC) | 0.665 | 0.870 |
| Average precision (AP) | 0.784 | 0.935 |
| True positives | 163 | 199 |
| True negatives | 1,737 | 1,787 |
| False positives | 80 | 30 |
| False negatives | 58 | 22 |

The RBF-SVM achieved superior performance across all reported benchmark metrics. Paired bootstrap analysis (2,000 stratified resamples) estimated an MCC improvement of 0.205 (95% confidence interval: 0.153–0.257). An exact McNemar test further supported the difference in paired classification performance.

## 6. Biological and taxonomic error analysis

- **Transmembrane-associated errors:** N-terminal TM annotations were enriched among false positives for both models. Within the TM-annotated negative subgroup, the SVM reduced the false-positive rate from 21.67% to 7.78%.

- **von Heijne false negatives:** Misclassifications were associated with reduced alanine frequencies at cleavage-site positions −3 and −1 and deviations from predominant upstream sequence patterns.

- **SVM false negatives:** Misclassified signal peptides exhibited narrower hydrophobic peaks, shorter hydrophobic runs, altered regional charge composition and greater mean signal peptide length.

- **Complementary predictions:** The SVM correctly classified 115 proteins misclassified by the von Heijne method, whereas the von Heijne method correctly classified 29 proteins misclassified by the SVM.

- **Taxonomic variation:** A significant association was detected between taxonomic group and von Heijne false-positive rates. No significant taxonomic associations were detected for the SVM error rates.

These analyses identify associations with prediction errors rather than establishing causal relationships.

## 7. Reproducing the workflow

The analyses were performed in Python using Google Colab. The principal dependencies include:

- `requests`, `pandas`, `numpy` and `biopython` for data retrieval and processing;
- MMseqs2 for sequence clustering;
- `scikit-learn` and `joblib` for model development and persistence;
- `scipy` and `statsmodels` for statistical analysis;
- `matplotlib`, `seaborn` and `logomaker` for visualisation.

Run the notebooks in numerical stage order, using the corresponding input files and preserving the predefined cross-validation assignments. Apply the saved training-derived feature ordering, scaling parameters and model configuration during benchmark inference. Do not refit models or optimise thresholds using benchmark labels.

Exact package versions were not recorded in the available project outputs. UniProtKB annotations may change over time, so newly retrieved datasets may differ from the archived project data.

## 8. Limitations and future directions

Separate class-wise clustering does not guarantee complete cross-class homology independence. Annotation-based negative labels may also contain uncertainty, and fixed N-terminal windows may incompletely represent atypical or unusually long signal peptides. Some feature engineering decisions were exploratory, and biological error analyses involving small subgroups require cautious interpretation. External validation on independently collected datasets would strengthen generalisability assessments.

Future work could investigate hybrid representations incorporating PSWM scores into the SVM, alternative feature selection strategies, adaptive sequence windows, membrane topology descriptors and protein language model embeddings.

## 9. Conclusion

The feature-based RBF-SVM demonstrated improved protein-level signal peptide classification relative to the classical von Heijne predictor on the evaluated benchmark. The results highlight the value of integrating biological sequence knowledge with supervised machine learning, while demonstrating that discrimination between signal peptides and N-terminal transmembrane regions remains challenging.
