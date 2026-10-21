# KIANA_LAB — Stage 3: Dataset Quality Control and Biological Characterization

**Group 13**

## Overview

Stage 3 of the KIANA_LAB bioinformatics project focuses on quality control, statistical characterization, and visualization of protein datasets prepared for signal peptide prediction.

The datasets were generated during earlier project stages and contain signal-peptide-positive (SP-positive) and signal-peptide-negative (SP-negative) proteins.

The main objectives of Stage 3 were to:

1. Evaluate sequence quality and identify ambiguous amino acid residues.
2. Investigate potentially problematic sequences before downstream analysis.
3. Generate quality-controlled datasets while preserving the original files.
4. Validate the consistency of training and benchmarking datasets.
5. Characterize protein lengths, signal peptide lengths, amino acid composition, and taxonomic representation.
6. Investigate sequence conservation around signal peptide cleavage sites.
7. Examine additional annotations relevant to subsequent machine-learning experiments.

All analyses were performed in Python using Google Colab.

## 1. Dataset Description

The project includes two independent data partitions:

- **Training dataset:** Used for model development and cross-validation in Stage 4.
- **Benchmarking dataset:** Reserved for independent model evaluation.

Both partitions contain SP-positive and SP-negative protein sequences.

### Dataset Composition

| Dataset | Original | After Quality Control |
|---|---:|---:|
| Positive training | 883 | 882 |
| Negative training | 7,265 | 7,265 |
| Positive benchmarking | 221 | 221 |
| Negative benchmarking | 1,817 | 1,817 |
| **Total** | **10,186** | **10,185** |

Only one positive training protein was excluded during Stage 3 quality control.

The final training dataset contains **8,147 proteins**, while the independent benchmarking dataset contains **2,038 proteins**.

### Class Imbalance

The training dataset contains substantially more negative than positive proteins.

- Positive training proteins: approximately 10.8%
- Negative training proteins: approximately 89.2%

This imbalance is important for subsequent machine-learning evaluation. Accuracy alone may be misleading, so Stage 4 should consider metrics such as precision, recall, balanced accuracy, and Matthews correlation coefficient (MCC).

## 2. Sequence Quality Control

### 2.1 Detection of Ambiguous Amino Acids

Signal peptide sequences were inspected for residues outside the 20 standard amino acids:

`ACDEFGHIKLMNPQRSTVWY`

The ambiguous residue `X` represents an unspecified amino acid and can affect sequence-based biological analyses.

Non-standard residues were investigated before deciding whether a protein should be excluded.

### 2.2 Investigation of P02809

**Accession:** `P02809`

**Organism:** *Macaca fascicularis*

**Original partition:** Positive training dataset

The sequence-quality investigation identified:

| Property | Value |
|---|---:|
| Full protein length | 61 amino acids |
| Signal peptide length | 19 amino acids |
| Ambiguous residues within the SP | 10 |
| Fraction of ambiguous SP residues | Approximately 52.6% |

More than half of this protein's annotated signal peptide was represented by `X`.

This level of ambiguity substantially limits its usefulness for analyses involving amino acid frequencies, sequence conservation, and cleavage-site motifs.

### 2.3 Investigation of the MMseqs2 Cluster

The original MMseqs2 clustering results were examined to identify related sequences.

The cluster associated with `P02809` contained:

- `P02809`
- `P02808`

Although `P02808` did not contain ambiguous residues, it was not used as a replacement because the required metadata and its eligibility for inclusion in the final dataset had not been established.

Replacing a cluster representative without adequately validating the replacement could introduce inconsistencies between the sequence files, annotations, and dataset partitions.

**Final decision:** Exclude `P02809` without replacing it.

The original MMseqs2 clustering outputs were preserved for provenance.

### 2.4 Investigation of Q27972

The benchmarking protein `Q27972` was also found to contain an ambiguous residue within its annotated signal peptide.

However, this protein contained only one such residue, located outside the cleavage-site window selected for sequence-logo analysis.

Unlike `P02809`, its signal peptide was not extensively ambiguous.

**Final decision:** Retain `Q27972` in the benchmarking dataset.

For amino acid composition analysis, ambiguous residues were excluded from the frequency denominator.

### 2.5 Quality-Control Correction

The accession `P02809` was removed from the final master and training datasets.

The correction produced the following files:

| Output file | Description |
|---|---|
| `master_dataset_qc.tsv` | Corrected combined dataset |
| `positive_train_qc.fasta` | Corrected positive training sequences |
| `positive_train_qc.tsv` | Corrected positive training metadata |
| `positive_train_extended_qc.tsv` | Corrected extended positive training metadata |
| `training_qc.fasta` | Corrected combined training sequences |
| `training_with_cv_folds_qc.tsv` | Corrected training metadata with existing CV assignments |

The original Stage 2 files were not overwritten.

No new clustering, dataset splitting, or cross-validation fold assignment was performed during Stage 3.

### 2.6 Validation After Correction

Accession-set consistency checks confirmed that:

- Corrected positive training FASTA and extended TSV files contain identical accession sets.
- Corrected combined training FASTA and cross-validation metadata contain identical accession sets.
- Corrected combined training FASTA and the training partition of the master dataset contain identical accession sets.

All three checks returned `True`.

The corrected datasets are therefore consistent at the accession-set level.

## 3. Statistical and Biological Analyses

Five principal figures were generated.

### Figure 1 — Protein Length Distribution

**File:** `protein_length_distribution.png`

Protein length distributions were compared between SP-positive and SP-negative proteins in the training and benchmarking datasets.

Histograms were normalized within each class to allow meaningful comparison despite differences in class sizes.

**Purpose:** Evaluate protein-length characteristics and identify potential dataset biases that might influence machine-learning predictions.

### Figure 2 — Signal Peptide Length Distribution

**File:** `sp_length_distribution_final.png`

The distributions of signal peptide lengths were compared between training and benchmarking positives.

Descriptive statistics included means, medians, standard deviations, and ranges.

| Statistic | Training SPs | Benchmarking SPs |
|---|---:|---:|
| Number of proteins | 882 | 221 |
| Mean length | 22.97 aa | 22.95 aa |
| Median length | 22 aa | 22 aa |
| Standard deviation | 6.09 aa | 5.64 aa |
| Minimum length | 14 aa | 14 aa |
| Maximum length | 83 aa | 64 aa |

**Observation:** The two partitions have very similar mean and median signal peptide lengths, suggesting broadly comparable signal peptide length distributions.

### Figure 3 — Amino Acid Composition

**File:** `aa_composition_grouped.png`

The frequencies of the 20 standard amino acids were calculated across annotated signal peptide sequences from both partitions.

These distributions were compared with a SwissProt amino acid frequency reference.

Amino acids were grouped into:

- Apolar
- Aromatic
- Polar
- Charged

**Purpose:** Examine biochemical properties of signal peptides, particularly the enrichment of hydrophobic amino acids associated with their membrane-targeting function.

Ambiguous amino acids were excluded from the frequency denominator.

The numerical SwissProt reference frequencies are recorded in the Stage 3 notebook; their original reference source should be documented alongside the analysis.

### Figure 4 — Taxonomic Distribution

**File:** `taxonomic_classification.png`

The taxonomic composition of the training and benchmarking datasets was examined using kingdom and organism annotations.

The figure includes:

- Kingdom distributions in training and benchmarking datasets.
- Comparison of the ten most frequent species, selected according to the training dataset.

**Purpose:** Identify taxonomic representation and possible sampling biases.

The figure summarizes positive and negative proteins together and does not independently establish kingdom-specific differences in signal peptide biology.

### Figure 5 — Cleavage-Site Sequence Logos

**Files:**
- `cleavage_site_sequence_logos_qc.png`
- `cleavage_site_sequence_logos_qc.svg`

Sequence logos were generated using the annotated cleavage positions of SP-positive proteins.

Each full-length protein was matched with its annotated signal peptide, and a 15-residue window was extracted around the cleavage site.

The window contains:

- 13 residues before the cleavage boundary: positions −13 to −1.
- 2 residues after the cleavage boundary: positions +1 and +2.

The analysis used:

| Dataset | Cleavage-site windows |
|---|---:|
| Training | 882 |
| Benchmarking | 221 |

Positional amino acid frequencies were calculated and transformed into information-content matrices using `logomaker`.

**Biological interpretation:**

The sequence logos reveal characteristic amino acid preferences around signal peptide cleavage sites.

Small residues, particularly alanine, are strongly represented at position −1, while positions −3 and −1 show patterns consistent with the known signal peptidase cleavage-site preferences.

Upstream positions also exhibit enrichment of hydrophobic residues.

The training and benchmarking logos display broadly similar sequence characteristics.

## 4. Additional Exploration of Extended Metadata

After completing the five principal figures, the extended positive and negative TSV datasets were inspected.

### Extended Positive Metadata

The positive datasets include:

`accession`, `organism`, `kingdom`, `protein_length`, `cleavage_pos`, `sp_length`, `sp_sequence`, `taxon_id`, `lineage`

These annotations support the signal peptide length, sequence composition, cleavage-site, and taxonomic analyses.

### Extended Negative Metadata

The negative datasets include:

`accession`, `organism`, `kingdom`, `protein_length`, `n_terminal_tm`, `tm_start_pos`, `tm_end_pos`, `tm_length`, `tm_sequence`, `taxon_id`, `lineage`

The transmembrane-related columns provide useful information for investigating potentially difficult SP-negative examples.

### N-Terminal Transmembrane Annotations

| Dataset | With annotated N-terminal TM | Without annotated N-terminal TM |
|---|---:|---:|
| Negative training | 757 (10.4%) | 6,508 (89.6%) |
| Negative benchmarking | 180 (9.9%) | 1,637 (90.1%) |

The annotated transmembrane sequences were checked for:

- Missing location, length, and sequence information.
- Agreement between sequence lengths and annotated TM lengths.
- Agreement between coordinate-derived lengths and annotated lengths.

The performed checks passed.

### TM Length Investigation

The median annotated TM segment length was 21 amino acids in both partitions.

A particularly large fraction of annotated TM segments had exactly this length:

- Training: 509 of 757 (67.2%)
- Benchmarking: 124 of 180 (68.9%)

The Stage 1 extraction function selected exact UniProt transmembrane feature coordinates where the start position was within residues 1–90. It did not impose a fixed length of 21 amino acids.

Nevertheless, annotation or prediction conventions underlying the UniProt features may influence the observed length distribution.

For this reason, TM length distributions were not interpreted as purely biological evidence of a fixed transmembrane-helix length.

### Decision on Additional Figures

No additional figure was generated from the extended metadata.

The most relevant unanswered question is whether SP-negative proteins with annotated N-terminal transmembrane regions are more likely to be misclassified as signal-peptide-positive.

This question is better addressed through model error analysis in Stage 4.

## 5. Relevance to Stage 4 — Machine Learning

Stage 3 prepares the corrected data for signal peptide classification.

Important considerations for Stage 4 include:

**Class imbalance:** Positive sequences make up a relatively small proportion of the dataset.

**Independent benchmarking:** Benchmark data should remain separate from model selection and hyperparameter tuning.

**Cross-validation:** Existing training fold assignments should be preserved.

**Sequence quality:** The excluded sequence `P02809` should not reappear in training inputs or derived feature matrices.

**False-positive analysis:** Investigate whether negatives with N-terminal TM regions have elevated false-positive rates.

**False-negative analysis:** Examine which genuine signal peptides are missed by the classifier and whether they have unusual sequence properties.

These analyses can help connect predictive performance with biological sequence characteristics.

## 6. Tools and Libraries

The analyses were developed in Google Colab with Python.

Principal libraries:

- `pandas` — DataFrames, data inspection, and metadata analysis.
- `NumPy` — Numerical operations.
- `Matplotlib` — Figure generation.
- `Seaborn` — Statistical visualization.
- `Biopython` — FASTA parsing and sequence handling.
- `Logomaker` — Sequence-logo generation.

Earlier dataset preparation used UniProt protein annotations and MMseqs2 sequence clustering.

## 7. Repository Outputs

Suggested GitHub structure:

```text
Stage_3/
├── README.md
├── Stage_3.ipynb
├── data/
│   ├── master_dataset_qc.tsv
│   ├── positive_train_qc.fasta
│   ├── positive_train_qc.tsv
│   ├── positive_train_extended_qc.tsv
│   ├── training_qc.fasta
│   └── training_with_cv_folds_qc.tsv
└── figures/
    ├── protein_length_distribution.png
    ├── sp_length_distribution_final.png
    ├── aa_composition_grouped.png
    ├── taxonomic_classification.png
    ├── cleavage_site_sequence_logos_qc.png
    └── cleavage_site_sequence_logos_qc.svg
```

The original input files remain part of the Stage 2 dataset provenance and are required to reproduce the QC-correction process from scratch.

## 8. Reproducibility

To reproduce the analyses:

1. Open the Stage 3 notebook in Google Colab.
2. Upload the required original Stage 2 TSV, FASTA, and clustering files to `/content`.
3. Install the required libraries using the notebook setup cells.
4. Execute the notebook in order, beginning with sequence quality control.
5. Generate and validate the quality-controlled datasets.
6. Reproduce the statistical analyses and figures.
7. Export the final outputs.

Google Colab's `/content` directory is temporary. Files must be restored after a runtime reset.

Quality-control corrections are applied to copies of the original datasets rather than overwriting their source files.

## 9. Conclusion

Stage 3 established a quality-controlled, statistically characterized dataset for downstream signal peptide prediction.

The principal achievements were:

- Identification and investigation of ambiguous signal peptide residues.
- Documented exclusion of the highly ambiguous protein `P02809`.
- Preservation of the original dataset and clustering provenance.
- Generation and validation of six corrected output files.
- Characterization of protein lengths, signal peptide lengths, amino acid composition, and taxonomy.
- Identification of conserved cleavage-site sequence patterns.
- Exploration of annotated N-terminal transmembrane segments in negative proteins.
- Identification of biologically motivated questions for Stage 4 model error analysis.

**Final dataset:** 10,185 proteins, including 8,147 training proteins and 2,038 independent benchmarking proteins.

The corrected dataset is ready for subsequent machine-learning experiments, subject to appropriate model-level validation and leakage checks in Stage 4.
