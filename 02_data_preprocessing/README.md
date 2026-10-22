# Stage 2: Data Preparation

## Objective

This stage of the project focuses on generating non-redundant and unbiased datasets that can be used for training and benchmarking machine learning models. The process involves clustering, representative selection, TSV filtering, and final dataset splitting.


## 1. Environment Setup & Tool Pipeline Configuration

To execute sequence clustering, data manipulation, and split partitioning, the working environment was configured with specialized computational biology and data science tools:
- **Sequence Clustering Tooling**: Installed **MMseqs2** (*Many-against-Many sequence searching*) via `apt-get` to handle fast, memory-efficient clustering across large sequence sets.
- **Biopython Environment**: Installed `biopython` via `pip` to facilitate parsing, filtering, and writing FASTA formats via `Bio.SeqIO`.
- **Core Python Libraries**: Leveraged `pandas` for tabular metadata handling, and `scikit-learn` (`train_test_split`, `StratifiedKFold`) for balanced, non-overlapping dataset partitioning.

---

## 2. Sequence Redundancy Reduction (MMseqs2 Easy-Cluster)

To eliminate sequence redundancy and prevent evaluation bias caused by near-identical protein sequences across splits, **MMseqs2 (`easy-cluster`)** was applied independently to both positive and negative datasets.

### Clustering Parameters
- `--min-seq-id 0.3`: Sequence identity threshold set to **30%**, ensuring that sequences sharing $\ge 30\%$ identity belong to the same cluster.
- `-c 0.4`: Minimum alignment coverage threshold set to **40%**.
- `--cov-mode 0`: Bidirectional coverage requirement (evaluates coverage against both target and query lengths).
- `--cluster-mode 1`: Connected component clustering algorithm.

### Clustering Yields
- **Positive Set (Label 1)**:
  - **Raw Input**: 2,957 protein sequences.
  - **Clustered Representatives**: 1,104 non-redundant sequences retained.
  - **Redundancy Reduction Ratio**: **~62.7%** of original sequences removed.
- **Negative Set (Label 0)**:
  - **Raw Input**: 20,974 protein sequences.
  - **Clustered Representatives**: 9,082 non-redundant sequences retained.
  - **Redundancy Reduction Ratio**: **~56.7%** of original sequences removed.

---

## 3. Metadata Filtering & Accession Mapping

Following redundancy reduction, metadata files were synchronized with the retained sequence representatives:
- Unique protein accession IDs were parsed directly from the headers of MMseqs2 representative output files (`*_rep_seq.fasta`).
- Standard (`positive_proteins.tsv`, `negative_proteins.tsv`) and extended metadata tables were filtered by joining/matching accession IDs against the representative sequence list.
- **Output**: Exactly **1,104 positive** and **9,082 negative** clean, non-duplicate metadata rows were generated and verified.

---

## 4. Train / Benchmark Split (80/20 Partitioning)

To establish an independent benchmark dataset for final model evaluation, an **80/20 train/test split** was performed separately for positive and negative subsets using `train_test_split` with `random_state=42`.

### Partitioning Results
- **Positive Set (1,104 total)**:
  - **Training Split (80%)**: 883 sequences
  - **Benchmark Split (20%)**: 221 sequences
- **Negative Set (9,082 total)**:
  - **Training Split (80%)**: 7,265 sequences
  - **Benchmark Split (20%)**: 1,817 sequences
- **Data Leakage Verification**: Set intersection between training IDs and benchmark IDs returned `set()`, confirming **0% sequence overlap** between training and evaluation splits.

---

## 5. 5-Fold Stratified Cross-Validation Setup

To support robust internal model validation, the training dataset (**8,148** sequences total: 883 positive, 7,265 negative) was partitioned into **5 stratified folds** using `StratifiedKFold(n_splits=5, shuffle=True, random_state=42)`.

### Fold Distribution
- **Class Balance per Fold**:
  - **Positive Instances**: ~176–177 per fold (~10.8% of each fold).
  - **Negative Instances**: ~1,453 per fold (~89.2% of each fold).
  - **Total Sequences per Fold**: ~1,629–1,630 sequences.
- Fold assignments (`1` to `5`) were explicitly annotated in the master dataframe, while benchmark sequences were assigned a fold ID of `-1`.

---

## 6. Master Dataset Consolidation

All filtered sequences, standard metadata fields, extended metadata attributes, dataset designations (`train` vs. `benchmark`), and cross-validation fold IDs were merged into a single comprehensive table: `master_dataset.tsv`.

- **Total Row Count**: **10,186** rows
- **Columns Included**: Accession ID, Sequence, Length, Organism/Taxonomy, Primary Label, Dataset Designation, Fold Assignment, and Extended Features.

---

## 7. FASTA Export & Final Packaging

1. **FASTA File Generation**:
   - `training.fasta`: Contains **8,148** sequence records corresponding to training fold assignments (`fold_id >= 1`).
   - `benchmark.fasta`: Contains **2,038** sequence records corresponding to benchmark fold assignments (`fold_id == -1`).
2. **Integrity Validation**:
   - Header accessions in both FASTA files were programmatically verified against `master_dataset.tsv` to ensure 100% ID matching and zero missing records.
3. **Archive Packaging**:
   - All generated datasets (`master_dataset.tsv`, `training.fasta`, `benchmark.fasta`, and intermediate filtered TSVs) were compressed into `KIANA_LAB_Stage2.zip` and downloaded automatically.

---

## 8. Summary Statistics Matrix

| Dataset Partition | Total Raw Input | Representative (MMseqs2 30%) | Training Set (80%) | Benchmark Set (20%) | Cross-Val Fold Size (Avg) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Positive Set (Label 1)** | 2,957 | 1,104 | 883 | 221 | ~176.6 / fold |
| **Negative Set (Label 0)** | 20,974 | 9,082 | 7,265 | 1,817 | ~1,453.0 / fold |
| **Total Combined** | **23,931** | **10,186** | **8,148** | **2,038** | **~1,629.6 / fold** |

---

## 9. Key Quality Assurance Checks

- **Redundancy Reduction**: ~57%–63% sequence reduction ensures model training is not biased towards over-represented protein families.
- **Zero Homology/Split Leakage**: Benchmarking set is strictly isolated from training folds (`train_ids ∩ benchmark_ids = ∅`).
- **Class Balance Preservation**: Both dataset splits and cross-validation folds strictly maintain the original 1:8.2 positive-to-negative class ratio.
- **Pipeline Reproducibility**: Fixed random seed (`random_state=42`) across all sampling operations guarantees exact execution reproducibility.
