# LAB2_project - Data Preparation

This stage of the project focuses on generating non-redundant and unbiased datasets for training and benchmarking machine learning models. To prevent data leakage and performance inflation, protein sequences are clustered to select unique representatives before performing cross-validation and benchmarking splits.

---

## Workflow Details

### 1. Sequence Clustering & Redundancy Removal

Positive and negative datasets were clustered independently using **MMseqs2** to reduce sequence redundancy and prevent highly similar proteins from leaking between training and benchmarking sets.

#### Parameters & Rationale
* **Minimum Sequence Identity (`--min-seq-id 0.3`):** 30% identity threshold to keep sequence similarity out of the "twilight zone" and prevent memorization.
* **Minimum Coverage (`-c 0.4`):** 40% alignment coverage to capture relevant local and domain similarities.
* **Coverage Mode (`--cov-mode 0`):** Requires coverage thresholds to be satisfied for both the query and target sequences.
* **Cluster Mode (`--cluster-mode 1`):** Uses Connected-Components clustering algorithm.

#### Command Execution

**Positive Sequences:**
```bash
mmseqs easy-cluster ../output/pos.fasta cluster-results-pos tmp \
  --min-seq-id 0.3 -c 0.4 --cov-mode 0 --cluster-mode 1
