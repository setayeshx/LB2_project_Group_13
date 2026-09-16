# LB2_project_Group_13
## Project Purpose

Accurate identification of N-terminal signal peptides (SPs) is a crucial subproblem of subcellular localization and protein function prediction, as SPs target nascent proteins to the ER-Golgi secretory pathway or extracellular space. Since experimental localization techniques are labor-intensive, fast and reproducible *in-silico* predictors are required for large-scale genome annotation and biomedical applications.

This repository provides an end-to-end machine learning framework designed to:
* **Automate Data Curation:** Extract high-quality, experimentally verified (ECO:0000269) positive and negative eukaryotic datasets from UniProtKB via REST API.
* **Distinguish Hard Cases:** Specifically evaluate performance against false-positive risks like N-terminal transmembrane helices.
* **Benchmark Predictive Models:** Compare statistical weight-matrix approaches (von Heijne algorithm) against machine learning classifiers (SVMs) for signal peptide detection and exact cleavage-site prediction.

