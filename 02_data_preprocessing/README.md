# Stage 2 — Data preparation

## Objective 
Reduce redundancy in the datasets, generate training and benchmarking sets, and create 5-fold cross-validation subsets for robust model evaluation



## Preprocessing and split

 **a) clustering**
 
 Positive and negative sequences were clustered separately to avoid redundancy, which could bias the classification methods, with MMseqs2; and kept one representative from each cluster.

Parameters:

-`Minimum sequence identity: 30% (--min-seq-id 0.3)`

-`Coverage: 40% (-c 0.4)`

-`Coverage mode: 0 (--cov-mode 0)`

-`Cluster mode: 1 (--cluster-mode 1)`

The run produced:

| Set | SP-positive | SP-negative | Total |
|---|---:|---:|---:|
| Training | 882 | 7,266 | 8,148 |
| Benchmarking | 221 | 1,816 | 2,037 |
| **Total** | **1,103** | **9,082** | **10,185** |

**b) Data Splitting and Cross-Validation**

We used an 80/20 stratified training/benchmarking split and assigned five stratified CV folds to the training data (`random_state=42`). Benchmarking entries are marked with `cv_fold = -1`.

The generated files are under `outputs/`, including cluster mappings, representative FASTAs, `master_dataset.tsv`, and the training and benchmarking FASTAs. 



## Input and code

The four input files are in `inputs/`: positive and negative TSVs, each with its matching FASTA. The TSVs have **no header row**. The scripts read them using these column names:

- Positive: `accession`, `species`, `kingdom`, `length`, `cleavage_site`
- Negative: `accession`, `species`, `kingdom`, `length`, `tm_first_90`

You can run `scripts/Data_preparation_UPDATED.ipynb` in Colab or use `scripts/stage2_updated.py` from the command line. The Python script needs MMseqs2, pandas, Biopython, and scikit-learn. Example:

```bash
python scripts/stage2_updated.py --project-root <repo-root>
```
