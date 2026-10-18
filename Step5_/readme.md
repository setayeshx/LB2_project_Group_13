# 05. SVM for Signal Peptide Detection

## What we did in this step

For Step 5 we built an SVM model to classify proteins as signal peptide positive or negative.

We used the training set that was already prepared in Step 2, so we did not make a new split here. The training set has **8,148 proteins**, with:

- 7,266 SP-negative proteins
- 882 SP-positive proteins

The independent benchmarking set was not used in this step. We kept it separate so we can use it later for the final comparison with the von Heijne method.

The main notebook for this step is:

`Group13_Step5_SVM_COMPLETE.ipynb`

The notebook can be run in Google Colab from top to bottom.

---

## Input files

The notebook uses:

- `master_dataset.tsv`
- `training.fasta`

From the master dataset we only use the rows where:

```text
set = training
```

We also keep the same `cv_fold` assignments from Step 2.

---

## Features

We converted every protein sequence into numerical features that can be used by the SVM.

We ended up with **39 features in total**.

### Amino acid composition

The amino acid composition was calculated from the **first 22 residues** of each protein.

This gives 20 features, one for each standard amino acid.

### Hydrophobicity

Because signal peptides normally have a hydrophobic region, we also calculated hydrophobicity features from the first 40 residues using the Kyte-Doolittle scale and a sliding window of 5.

We used:

- mean hydrophobicity
- maximum hydrophobicity
- position of the maximum

### Aliphatic character

We calculated a local aliphatic index from the first 40 residues.

Again, we used:

- mean value
- maximum value
- position of the maximum

### TM propensity

We also added a sequence-based transmembrane propensity profile using the first 80 residues.

The features were:

- mean TM propensity
- maximum TM propensity
- position of the maximum

The `tm_first_90` column from Step 2 was **not used as an input feature**. We only kept it as metadata because it can be useful later when checking false positives.

### Secondary structure propensities

For both alpha helix and beta sheet propensity we calculated profiles over the first 40 residues.

For each one we used:

- mean value
- maximum value
- position of the maximum

### Charge

We calculated local charge over the first 22 residues using a small sliding window.

The charge features were:

- maximum local charge
- position of the maximum
- minimum local charge
- position of the minimum

So the final feature set was:

| Feature type | Number |
|---|---:|
| Amino acid composition | 20 |
| Hydrophobicity | 3 |
| Aliphatic character | 3 |
| TM propensity | 3 |
| Alpha helix propensity | 3 |
| Beta sheet propensity | 3 |
| Charge | 4 |
| **Total** | **39** |

---

## Cross-validation

We reused the 5 folds already made in Step 2.

For every round we used:

- 3 folds for training
- 1 fold for validation
- 1 fold for testing

The validation fold was used for choosing the model settings and the test fold was only used after the model had already been selected.

The folds were:

| Round | Training | Validation | Test |
|---:|---|---:|---:|
| 1 | 3, 4, 5 | 2 | 1 |
| 2 | 1, 4, 5 | 3 | 2 |
| 3 | 1, 2, 5 | 4 | 3 |
| 4 | 1, 2, 3 | 5 | 4 |
| 5 | 2, 3, 4 | 1 | 5 |

This is the same general setup we used for the von Heijne part, so the two methods can be compared more fairly later.

---

## SVM setup

Before training the SVM, the features were standardized using `StandardScaler`.

We used:

```python
class_weight="balanced"
```

because the training set has many more negative proteins than positive proteins.

We tested two kernels:

- linear
- RBF

For the linear SVM we tested:

```text
C = 0.1, 1, 10
```

For the RBF SVM we tested:

```text
C = 0.1, 1, 10
gamma = scale, 0.01, 0.1
```

For each round, the model with the best **validation MCC** was selected.

---

## Feature selection

We also wanted to see if we could get the same or better performance using fewer features.

For this we trained a Random Forest on the training folds and ranked the features using feature importance.

Then we tested:

```text
10 features
20 features
30 features
39 features
```

The number of features was chosen using the validation MCC.

After choosing the number of features, the SVM parameters were optimized again using only those features.

In our case, **all 5 rounds selected all 39 features**.

So feature selection did not reduce the final model. The full feature set gave the best validation result every time.

---

# Results

## Average cross-validation performance

The final average performance across the five test folds was:

| Metric | Mean ± SD |
|---|---:|
| Accuracy | **0.969 ± 0.006** |
| Precision | **0.833 ± 0.060** |
| Recall | **0.904 ± 0.033** |
| F1 | **0.865 ± 0.020** |
| MCC | **0.850 ± 0.020** |

We mainly focused on MCC because the dataset is imbalanced.

---

## Results for each round

| Round | Kernel | C | Gamma | Accuracy | Precision | Recall | F1 | MCC |
|---:|---|---:|---|---:|---:|---:|---:|---:|
| 1 | RBF | 10 | scale | 0.975 | 0.890 | 0.875 | 0.883 | 0.868 |
| 2 | RBF | 10 | 0.01 | 0.971 | 0.827 | 0.921 | 0.872 | 0.857 |
| 3 | RBF | 10 | 0.01 | 0.967 | 0.812 | 0.904 | 0.856 | 0.838 |
| 4 | RBF | 10 | scale | 0.974 | 0.890 | 0.869 | 0.879 | 0.865 |
| 5 | RBF | 1 | scale | 0.959 | 0.746 | 0.949 | 0.835 | 0.820 |

The RBF kernel was selected in all five rounds.

This suggests that the separation between SP-positive and SP-negative proteins was not completely linear with the features we used.

---

## Combined predictions

Since every training protein appears once in a test fold across the 5 rounds, we also combined all test predictions.

The total confusion matrix was:

| | Predicted negative | Predicted positive |
|---|---:|---:|
| **True negative** | **7100** | **166** |
| **True positive** | **85** | **797** |

So overall we had:

- TN = 7100
- FP = 166
- FN = 85
- TP = 797

![Combined cross-validation confusion matrix](visualization/confusion_combined_all_features.png)

---

## Feature importance

The Random Forest feature rankings were quite similar between the different rounds.

The most important features on average were:

| Rank | Feature | Mean importance |
|---:|---|---:|
| 1 | `tm80_max` | 0.1883 |
| 2 | `hydro40_max` | 0.1470 |
| 3 | `hydro40_mean` | 0.1206 |
| 4 | `tm80_max_pos` | 0.1026 |
| 5 | `aliphatic40_max` | 0.0702 |
| 6 | `aa22_L` | 0.0439 |
| 7 | `beta40_max` | 0.0402 |
| 8 | `tm80_mean` | 0.0388 |
| 9 | `hydro40_max_pos` | 0.0295 |
| 10 | `aliphatic40_mean` | 0.0294 |

The top features mostly describe hydrophobicity and membrane-like properties.

This makes sense for signal peptides because their N-terminal region normally contains a hydrophobic core. Leucine composition was also one of the stronger features, which is consistent with what we already saw during the dataset analysis.

Example feature importance plots:

![Feature importance round 1](visualization/feature_importance_round1.png)

![Feature importance round 5](visualization/feature_importance_round5.png)

---

## Files produced

The notebook produces the following main result files:

```text
training_features.tsv
svm_cv_results.tsv
svm_cv_summary.tsv
svm_model_selection.tsv
selected_features_by_round.tsv
```

It also saves the hyperparameter searches for every round:

```text
grid_all_round1.tsv
...
grid_all_round5.tsv

grid_selected_round1.tsv
...
grid_selected_round5.tsv
```

and the Random Forest feature rankings:

```text
feature_importance_round1.tsv
...
feature_importance_round5.tsv
```

The figures include:

```text
confusion_all_round1.png
...
confusion_all_round5.png

confusion_selected_round1.png
...
confusion_selected_round5.png

confusion_combined_all_features.png
confusion_combined_selected_features.png

feature_importance_round1.png
...
feature_importance_round5.png

feature_selection_round1.png
...
feature_selection_round5.png
```

---

## Notes

The benchmarking set was not used anywhere in this step.

We did not use it for:

- feature ranking
- selecting the number of features
- choosing the SVM kernel
- selecting C or gamma
- estimating the cross-validation performance

This is important because we want to keep the benchmark as an independent final test.

---

## Conclusion

The SVM performed well during cross-validation.

The average MCC was **0.850**, with a recall of around **0.90** and an F1 score of around **0.87**.

The RBF kernel was selected in every round, and all 39 features were kept after feature selection.

The most useful features were mainly related to hydrophobicity and transmembrane-like properties, which fits the biology of signal peptides.

The next step is to run the final SVM on the independent benchmarking set and compare the result with the von Heijne method.
