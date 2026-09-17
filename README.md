# LB2_project_Group_13
## Project Purpose

Accurate identification of N-terminal signal peptides (SPs) is a crucial subproblem of subcellular localization and protein function prediction, as SPs target nascent proteins to the ER-Golgi secretory pathway or extracellular space. Since experimental localization techniques are labor-intensive, fast and reproducible *in-silico* predictors are required for large-scale genome annotation and biomedical applications.

This repository provides an end-to-end machine learning framework designed to:
* **Automate Data Curation:** Extract high-quality, experimentally verified (ECO:0000269) positive and negative eukaryotic datasets from UniProtKB via REST API.
* **Distinguish Hard Cases:** Specifically evaluate performance against false-positive risks like N-terminal transmembrane helices.
* **Benchmark Predictive Models:** Compare statistical weight-matrix approaches (von Heijne algorithm) against machine learning classifiers (SVMs) for signal peptide detection and exact cleavage-site prediction.

## 01. Data Collection

**Notebook:** [`01_data_collection/Data_collection.ipynb`](./01_data_collection/Data_collection.ipynb)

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

### Notes / next steps

- The resulting sets are strongly imbalanced (2,956 positives vs. 16,330 negatives), which downstream modeling steps will need to account for (e.g. via subsampling or class weighting).
- The negative set intentionally still contains proteins with N-terminal transmembrane helices, since these are the main source of false positives for signal peptide predictors and are flagged for evaluation in a later step rather than removed here.
