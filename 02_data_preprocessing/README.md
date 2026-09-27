# Stage 2 — Data preparation

We updated this stage after the Stage 1 data-collection changes. The positive and negative TSV files now contain species and kingdom information, so we adjusted the way we read them and reran the preprocessing pipeline instead of reusing the old master dataset.

## Input and code

The four input files are in `inputs/`: positive and negative TSVs, each with its matching FASTA. The TSVs have **no header row**. The scripts read them using these column names:

- Positive: `accession`, `species`, `kingdom`, `length`, `cleavage_site`
- Negative: `accession`, `species`, `kingdom`, `length`, `tm_first_90`

You can run `scripts/Data_preparation_UPDATED.ipynb` in Colab or use `scripts/stage2_updated.py` from the command line. The Python script needs MMseqs2, pandas, Biopython, and scikit-learn. Example:

```bash
python scripts/stage2_updated.py --project-root <repo-root>
```

## Preprocessing and split

We clustered the positive and negative sequences separately using MMseqs2 and kept one representative from each cluster. The clustering settings were `--min-seq-id 0.3 -c 0.4 --cov-mode 0 --cluster-mode 1`.

The updated run produced:

| Set | SP-positive | SP-negative | Total |
|---|---:|---:|---:|
| Training | 882 | 7,266 | 8,148 |
| Benchmarking | 221 | 1,816 | 2,037 |
| **Total** | **1,103** | **9,082** | **10,185** |

We used an 80/20 stratified training/benchmarking split and assigned five stratified CV folds to the training data (`random_state=42`). Benchmarking entries are marked with `cv_fold = -1`.

The generated files are under `outputs/`, including cluster mappings, representative FASTAs, `master_dataset.tsv`, and the training and benchmarking FASTAs. Use these updated files rather than older representatives or temporary clustering output from the previous run.
