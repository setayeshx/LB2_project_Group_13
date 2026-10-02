# Stage 2 — Data preparation

## Objective 
Reduce redundancy in the datasets, generate training and benchmarking sets, and create 5-fold cross-validation subsets for robust model evaluation



## Preprocessing and split

 **a) clustering**
 
 Positive and negative sequences were clustered separately to avoid redundancy, which could bias the classification methods, with MMseqs2; Downstream dataset files were filtered using `Biopython` and `pandas` to retain only these non-redundant representative accessions (one representative from each cluster).


Parameters:

-`Minimum sequence identity: 30% (--min-seq-id 0.3)`

-`Coverage: 40% (-c 0.4)`

-`Coverage mode: 0 (--cov-mode 0)`

-`Cluster mode: 1 (--cluster-mode 1)`




**b) Data Splitting and Cross-Validation**

We used an 80/20 stratified training/benchmarking split and assigned five stratified CV folds to the training data,

- **Training set (80% — 8,158 entries):** Reserved for model training, feature extraction, and hyperparameter optimization.
- **Benchmarking / Holdout set (20% — 2,040 entries):** A strictly held-out "never-seen-before" evaluation set reserved solely to assess real-world generalization performance.
- **Stratification:** Maintained identical positive-to-negative class proportions across both training and benchmarking sets (`stratify=label`, `random_state=42`).

  To optimize models and validate performance without touching the holdout benchmarking set, the 80% training set was partitioned into 5 balanced folds:

- **Algorithm:** `StratifiedKFold(n_splits=5, shuffle=True, random_state=42)` via `scikit-learn`.
- **Fold recording:** Each training entry was assigned an explicit fold index recorded in a new `cv_fold` column with values `1` through `5` (`cv_fold = -1` for holdout benchmarking entries).
- **Class balance:** Class proportions ($SP^+$ vs. $SP^-$) are strictly preserved across each cross-validation fold.


The generated files are under `outputs/`, including cluster mappings, representative FASTAs, `master_dataset.tsv`, and the training and benchmarking FASTAs. 


**final summery and output**

| Set | SP-positive | SP-negative | Total |
|---|---:|---:|---:|
| Training set entries (80%)| 882 | 7,266 | 8,148 |
| Benchmarking set entries (20%)| 221 | 1,816 | 2,037 |
| **Total non-redundant entries** | **1,103** | **9,082** | **10,185** |

## Input and code

The four input files are in `inputs/`: positive and negative TSVs, each with its matching FASTA. The TSVs have **no header row**. The scripts read them using these column names:

- Positive: `accession`, `species`, `kingdom`, `length`, `cleavage_site`
- Negative: `accession`, `species`, `kingdom`, `length`, `tm_first_90`

You can run `scripts/Data_preparation_UPDATED.ipynb` in Colab or use `scripts/stage2_updated.py` from the command line. The Python script needs MMseqs2, pandas, Biopython, and scikit-learn. Example:

```bash
python scripts/stage2_updated.py --project-root <repo-root>
```
