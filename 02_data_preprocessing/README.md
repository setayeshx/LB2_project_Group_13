## Data Preparation 
**Objective:** Reduce redundancy in the datasets, generate training and benchmarking sets, and create 5-fold cross-validation subsets for robust model evaluation.

### a. Clustering
Positive and negative sequences were clustered separately using **MMseqs2** to avoid homology bias and data leakage between sets.

**Parameters:**
- Minimum sequence identity: 30% (`--min-seq-id 0.3`)
- Minimum alignment coverage: 40% (`-c 0.4`)
- Coverage mode: 0 (`--cov-mode 0`, both query and target must pass threshold)
- Cluster mode: 1 (`--cluster-mode 1`, connected components clustering)

**Execution Commands:**
```bash
# Positive dataset clustering
mmseqs easy-cluster pos.fasta cluster-results-pos tmp --min-seq-id 0.3 -c 0.4 --cov-mode 0 --cluster-mode 1

# Negative dataset clustering
mmseqs easy-cluster neg.fasta cluster-results-neg tmp --min-seq-id 0.3 -c 0.4 --cov-mode 0 --cluster-mode 1

```

**Outcome:** Representative sequences were selected from each cluster.

| Dataset | Input Sequences | No. of Clusters / Representatives | Output FASTA |
| --- | --- | --- | --- |
| **Positive ($SP^+$)** | 2,932 | 1,117 | `pos_cluster-results_rep_seq.fasta` |
| **Negative ($SP^-$)** | 20,615 | 9,082 | `cluster-results-neg_rep_seq.fasta` |

---

### b. Extract Representative IDs & Filter Metadata

A custom Python script was used to read the representative headers from the MMseqs2 output FASTA files and filter the original metadata TSVs (`positive-SP.tsv` and `negative-no-SP.tsv`).

The filtered dataset retains:

* UniProt Accession
* Protein Sequence & Length
* Subcellular Location / Cleavage Site annotation
* Signal Peptide Label (`1` = $SP^+$, `0` = $SP^-$)

---

### c. Data Splitting and 5-Fold Cross-Validation

**Stratified Splitting:**

* **80% Training Set:** Used for model training, feature weight matrix construction, and hyperparameter tuning.


* **20% Benchmarking Set:** Held out as an unseen test set for final performance evaluation.



**5-Fold Cross-Validation:**

* The 80% training set was split into 5 equal subsets using `StratifiedKFold`.
* The ratio of positive to negative sequences was strictly preserved across all folds.


* Each protein's split and fold assignment is recorded in the master TSV (`set` = `training`/`benchmarking` and `cv_fold` = `1..5`, where `-1` denotes the benchmarking set).



---

### d. Final Dataset Breakdown

| Set / Fold | Negative Sequences ($SP^-$) | Positive Sequences ($SP^+$) | Total Sequences |
| --- | --- | --- | --- |
| **Benchmarking Set (`cv_fold = -1`)** | 1,817 | 223 | 2,040 |
| **Fold 1** | 1,453 | 179 | 1,632 |
| **Fold 2** | 1,453 | 179 | 1,632 |
| **Fold 3** | 1,453 | 179 | 1,632 |
| **Fold 4** | 1,453 | 178 | 1,631 |
| **Fold 5** | 1,452 | 179 | 1,631 |
| **Total Non-Redundant Dataset** | **9,082** | **1,117** | **10,198** |

---

### Key Output Deliverable

* **`master_dataset.tsv`**: Master non-redundant dataset containing all metadata, target labels, train/benchmarking assignments, and cross-validation fold indices.



```

```
