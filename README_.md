# Group 13 — updated Stages 2 and 3

We reran data preparation and data analysis after the changes to the Stage 1 data-collection code. The newer TSV files include species and kingdom information, so the downstream files and figures also needed to be updated.

This ZIP contains **only Stages 2 and 3**. Before replacing anything, keep a copy of the current repository. Then replace the existing `02_data_preprocessing` and `03_data_analysis` folders with the ones in this ZIP. Please check with the rest of the group before pushing the changes to GitHub. Stage 1 and the later model stages are not included here.

## What changed in Stage 2?

We used the corrected Stage 1 TSV and FASTA files as input, ran MMseqs2 clustering again, and rebuilt the master dataset and splits.

- The scripts are `scripts/Data_preparation_UPDATED.ipynb` and `scripts/stage2_updated.py`.
- `inputs/` holds the four corrected Stage 1 files.
- Clustering used 30% minimum sequence identity and 40% coverage (`--min-seq-id 0.3 -c 0.4 --cov-mode 0 --cluster-mode 1`).
- The new master dataset contains **10,185 proteins**: 1,103 SP-positive and 9,082 SP-negative.
- Training: **8,148** proteins (882 positive; 7,266 negative). Benchmarking: **2,037** (221 positive; 1,816 negative).
- The training proteins have five stratified cross-validation fold assignments; benchmark entries have `cv_fold = -1`.

The old representative FASTA with 1,117 positives and temporary MMseqs2 folders have been left out to avoid mixing old and new results.

## What changed in Stage 3?

We ran data analysis using the new master dataset and corrected protein metadata. The analysis files are in `files/`, and the figures are in `visualization/` as both PNG and PDF.

- The runnable files are `scripts/data_analysis_UPDATED.ipynb` and `scripts/stage3_updated.py`.
- The graphs cover SP lengths, protein lengths, amino acid composition, species and kingdom distributions, and cleavage-site sequence logos.
- The training logo uses 881 of 882 positive proteins. P02809 (*Macaca fascicularis*) has an `X` in its cleavage-site window, so that window was skipped **only for the logo**. The protein is still in the dataset. All 221 benchmarking positives were used for that logo.
- Across the full dataset there are 446 distinct species labels. The broad-group counts are Metazoa 5,654; Fungi 2,609; Plants 1,705; Other 217.

## Before we finalize the project

The previous repository used a 10,198-protein master dataset. Anyone working on von Heijne, SVM, or benchmarking should check whether their model outputs were generated from that earlier version. If they were, those stages need to be rerun or otherwise reconciled with the new splits before we use the results in the report. **This ZIP does not include retrained models or updated benchmarking results.**
