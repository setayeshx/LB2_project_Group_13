# LB2_project_Group_13
## Project Purpose

Accurate identification of N-terminal signal peptides (SPs) is a crucial subproblem of subcellular localization and protein function prediction, as SPs target nascent proteins to the ER-Golgi secretory pathway or extracellular space. Since experimental localization techniques are labor-intensive, fast and reproducible *in-silico* predictors are required for large-scale genome annotation and biomedical applications.

This repository provides an end-to-end machine learning framework designed to:

- **Automate Data Curation:** Extract high-quality, experimentally verified (ECO:0000269) positive and negative eukaryotic datasets from UniProtKB via REST API.
- **Distinguish Hard Cases:** Specifically evaluate performance against false-positive risks like N-terminal transmembrane helices.
- **Benchmark Predictive Models:** Compare statistical weight-matrix approaches (von Heijne algorithm) against machine learning classifiers (SVMs) for signal peptide detection and exact cleavage-site prediction.

## 01. Data Collection

**Notebook:** [`01_data_collection/Data_collection.ipynb`](https://github.com/setayeshx/LB2_project_Group_13/blob/main/01_data_collection/Data_collection.ipynb)

### Overview

This step builds the two labeled datasets the whole project depends on: a **positive set** of eukaryotic proteins with experimentally confirmed N-terminal signal peptides (SPs), and a **negative set** of eukaryotic proteins that are reliably localized elsewhere and carry no signal peptide. Both are pulled directly from UniProtKB/Swiss-Prot via the REST API, so the datasets can be regenerated from scratch at any time.

### Data source and retrieval

- Queried `https://rest.uniprot.org/uniprotkb/search` for reviewed (Swiss-Prot), non-fragment eukaryotic entries (`taxonomy_id:2759`) with protein existence evidence at the protein level (`existence:1`) and length ≥ 40 residues.
- Used a `requests.Session` with automatic retries (`urllib3.Retry`, backoff on `500/502/503/504`) to make the download robust to transient API errors.
- Implemented cursor-based pagination by following the `Link: rel="next"` header returned by UniProt on each response, in batches of 500 entries, until the full result set was retrieved.
- Wrote a recursive `has_experimental_evidence()` helper that walks a feature or annotation's nested JSON structure looking for evidence code `ECO:0000269` (experimental evidence), used to enforce experimental — not just predicted — evidence throughout.

### Positive dataset (signal peptide present)

Query filters: `taxonomy_id:2759 AND reviewed:true AND fragment:false AND existence:1 AND length:[40 TO *] AND ft_signal_exp:*`

Each candidate entry was then filtered in Python to keep only signal peptides that are:

- Annotated as feature type `Signal`, with experimental evidence (`ECO:0000269`) on the feature itself.
- Bounded by **exact** start/end positions (uncertain/fuzzy boundaries rejected).
- At least 14 residues long (`end - start + 1 >= 14`).
- Not flagged in the feature description as "not cleaved" or "unknown", to exclude non-canonical or ambiguous signal peptides.

For each retained entry, accession, sequence length, and SP start/end positions were extracted and written out.

- **Entries retrieved:** 2,972
- **Entries after filtering:** 2,956
- **Output:** `positive-SP.tsv`, `positive-SP.fasta`

### Negative dataset (no signal peptide, known localization)

Query filters: `taxonomy_id:2759 AND reviewed:true AND fragment:false AND existence:1 AND length:[40 TO *] AND NOT ft_signal:*`

Candidates were then filtered in Python to require:

- No `Signal` feature at all (double-checked beyond the query's `NOT ft_signal:*`, as a safety net).
- At least one experimentally supported (`ECO:0000269`) subcellular location among a fixed set of compartments incompatible with the secretory pathway: **Cytosol, Nucleus, Mitochondrion, Plastid, Peroxisome, Cell membrane** — matching the exact compartment name or any of its named subcompartments.

For each retained entry, accession, sequence length, and the matched experimental location were extracted and written out.

- **Entries retrieved:** 66,177
- **Entries after filtering:** 16,330
- **Output:** `negative-no-SP.tsv`, `negative-no-SP.fasta`

### Correction to negative-set filtering

During validation of the data-collection workflow, we identified an issue in the original implementation of the negative-set localization filter.

The initial UniProt query retrieved all reviewed, non-fragment eukaryotic proteins with protein existence at evidence level 1, length ≥ 40 residues, and no annotated signal peptide:

`taxonomy_id:2759 AND reviewed:true AND fragment:false AND existence:1 AND length:[40 TO *] AND NOT ft_signal:*`

This produced 66,177 candidate proteins. The required subcellular-localization criteria were then reproduced manually in Python by inspecting the JSON annotations and requiring `ECO:0000269` within the selected localization object. This additional Python-level evidence check was more restrictive than the intended UniProt search and reduced the negative dataset to 16,330 proteins.

Removing the localization-evidence check entirely was also incorrect, because this made the selection too permissive and resulted in 33,676 negatives.

The issue was resolved by moving the required subcellular-localization selection directly into the UniProt query, using the experimentally supported UniProt subcellular-location terms specified for the project:

`(existence:1) AND (taxonomy_id:2759) AND (fragment:false) AND (reviewed:true) AND (length:[40 TO *]) AND ((cc_scl_term_exp:SL-0091) OR (cc_scl_term_exp:SL-0191) OR (cc_scl_term_exp:SL-0173) OR (cc_scl_term_exp:SL-0209) OR (cc_scl_term_exp:SL-0204) OR (cc_scl_term_exp:SL-0039)) AND NOT (ft_signal:*)`

These six UniProt subcellular-location terms correspond to the required negative-set compartments:

- **Cytosol**
- **Nucleus**
- **Mitochondrion**
- **Plastid**
- **Peroxisome**
- **Cell membrane**

With the corrected query, UniProt itself performs the required localization filtering. Therefore, no additional custom Python filtering of the subcellular-location evidence is required.

The Python negative-set filter is retained only as a safety check to reject any entry that unexpectedly contains a `Signal` feature.

The corrected run produced:

- **Negative entries retrieved:** 20,974
- **Negative entries after filtering:** 20,974
- **Positive entries retrieved:** 2,972
- **Positive entries after filtering:** 2,956

The reference result reported during the course was 20,975 negative entries. The current UniProt query returned 20,974, differing by one entry.

The final output files remain:

- `positive-SP.tsv`
- `positive-SP.fasta`
- `negative-no-SP.tsv`
- `negative-no-SP.fasta`

### Notes / next steps 

- The resulting sets are strongly imbalanced (2,956 positives vs. 16,330 negatives), which downstream modeling steps will need to account for (e.g. via subsampling or class weighting).
- The negative set intentionally still contains proteins with N-terminal transmembrane helices, since these are the main source of false positives for signal peptide predictors and are flagged for evaluation in a later step rather than removed here.

## 02. Data Preparation

**Notebook:** [`02_data_preparation/Data_preparation.ipynb`](https://github.com/setayeshx/LB2_project_Group_13/blob/main/02_data_preprocessing/Data_preparation.ipynb)

### Overview

This step processes the preliminary positive and negative datasets collected in Step 1 to eliminate sequence redundancy and construct robust, non-leakage training and benchmarking splits. High sequence similarity between training and evaluation sets leads to data leakage, producing over-optimistic performance estimates. By performing sequence clustering prior to partitioning and assigning cross-validation folds, we ensure strict biological independence across all dataset splits.

### Sequence clustering & redundancy reduction

Sequence redundancy was removed using **MMseqs2** (Connected Components clustering mode) independently for both the positive ($SP^+$) and negative ($SP^-$) datasets to prevent memorization of homologous proteins:

- **Command parameters:**
  - Sequence identity: `--min-seq-id 0.3` ($\ge 30\%$) to prevent overlap within the evolutionary "twilight zone".
  - Alignment coverage: `-c 0.4` ($\ge 40\%$) to ensure alignments span a significant portion of the sequence rather than brief local motifs.
  - Coverage mode: `--cov-mode 0` (requires coverage on both query and target sequences).
  - Cluster mode: `--cluster-mode 1` (Connected Components clustering) to enforce transitive cluster boundaries, merging all sequences connected by pairwise matches meeting the similarity thresholds into single clusters.
- **Representative selection:**
  - MMseqs2 automatically selected one representative sequence per cluster (`*_rep_seq.fasta`).
  - Downstream dataset files were filtered using `Biopython` and `pandas` to retain only these non-redundant representative accessions.

### Dataset partitioning (Train / Benchmarking split)

The final non-redundant dataset (10,198 entries) was split into two primary subsets using stratified sampling:

- **Training set (80% — 8,158 entries):** Reserved for model training, feature extraction, and hyperparameter optimization.
- **Benchmarking / Holdout set (20% — 2,040 entries):** A strictly held-out "never-seen-before" evaluation set reserved solely to assess real-world generalization performance.
- **Stratification:** Maintained identical positive-to-negative class proportions across both training and benchmarking sets (`stratify=label`, `random_state=42`).

### Stratified 5-fold cross-validation setup

To optimize models and validate performance without touching the holdout benchmarking set, the 80% training set was partitioned into 5 balanced folds:

- **Algorithm:** `StratifiedKFold(n_splits=5, shuffle=True, random_state=42)` via `scikit-learn`.
- **Fold recording:** Each training entry was assigned an explicit fold index recorded in a new `cv_fold` column with values `1` through `5` (`cv_fold = -1` for holdout benchmarking entries).
- **Class balance:** Class proportions ($SP^+$ vs. $SP^-$) are strictly preserved across each cross-validation fold.

### Final summary & output artifacts

- **Total non-redundant entries:** 10,198
- **Training set entries (80%):** 8,158
- **Benchmarking set entries (20%):** 2,040
- **Output:** `master_dataset.tsv`
