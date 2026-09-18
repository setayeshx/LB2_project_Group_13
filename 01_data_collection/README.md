**Notebook:** [`01_data_collection/Data_collection.ipynb`](01_data_collection/Data_collection.ipynb)

## Overview

This step builds the two labeled datasets the whole project depends on: a **positive set** of eukaryotic proteins with experimentally confirmed N-terminal signal peptides (SPs), and a **negative set** of eukaryotic proteins that are reliably localized elsewhere and carry no signal peptide. Both are pulled directly from UniProtKB/Swiss-Prot via the REST API, so the datasets can be regenerated from scratch at any time.

## Data source and retrieval

* Queried `https://rest.uniprot.org/uniprotkb/search` for reviewed (Swiss-Prot), non-fragment eukaryotic entries (`taxonomy_id:2759`) with protein existence evidence at the protein level (`existence:1`) and length $\ge$ 40 residues.
* Used a `requests.Session` with automatic retries (`urllib3.Retry`, backoff on `500/502/503/504`) to make the download robust to transient API errors.
* Implemented cursor-based pagination by following the `Link: rel="next"` header returned by UniProt on each response, in batches of 500 entries, until the full result set was retrieved.
* Wrote a recursive `has_experimental_evidence()` helper that walks a feature or annotation's nested JSON structure looking for evidence code `ECO:0000269` (experimental evidence), used to enforce experimental — not just predicted — evidence throughout.

## Positive dataset (signal peptide present)

Query filters: `taxonomy_id:2759 AND reviewed:true AND fragment:false AND existence:1 AND length:[40 TO *] AND ft_signal_exp:*`

Each candidate entry was then filtered in Python to keep only signal peptides that are:

* Annotated as feature type `Signal`, with experimental evidence (`ECO:0000269`) on the feature itself.
* Bounded by **exact** start/end positions (uncertain/fuzzy boundaries rejected).
* At least 14 residues long (`end - start + 1 >= 14`).
