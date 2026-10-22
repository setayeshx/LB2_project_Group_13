## Stage 3 — Data analysis (Quality Control, Biological Characterization) & visualization

## Objective

The aim of Stage 3 is to understand the structure and characteristics of the final dataset before model development. The analysis compares the training and benchmarking splits, SP-positive and SP-negative proteins, taxonomic composition, signal-peptide properties, amino-acid composition, and cleavage-site conservation.

The main objectives:

1. Evaluate sequence quality and identify ambiguous amino acid residues.
2. Investigate potentially problematic sequences before downstream analysis.
3. Generate quality-controlled datasets while preserving the original files.
4. Validate the consistency of training and benchmarking datasets.
5. Characterize protein lengths, signal peptide lengths, amino acid composition, and taxonomic representation.
6. Investigate sequence conservation around signal peptide cleavage sites.
7. Examine additional annotations relevant to subsequent machine-learning experiments.

The plots were generated in Python using `matplotlib`, `seaborn`, and `logomaker`.

## Dataset Description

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

### Sequence Quality Control: 

Identified and excluded P02809 due to extensive ambiguous amino acids in its signal peptide, while retaining Q27972 because its ambiguity was limited and outside the cleavage-site window. Generated and validated corrected datasets without modifying the original files or changing clustering and cross-validation assignments.

For a full explanation, scroll down to the last section of the README.

## Visual Statistical and Biological analysis

### 1. Protein length distributions

Protein length distributions were compared between SP-positive and SP-negative proteins in the training and benchmarking datasets.

Histograms were normalized within each class to allow meaningful comparison despite differences in class sizes.

<img width="4170" height="1485" alt="protein_length_distribution" src="https://github.com/user-attachments/assets/4c0cc6fe-2cbf-43ec-9956-eacf78879b11" />


### 2. Signal peptide length distribution

Signal-peptide length is defined only for SP-positive proteins, so this figure compares the positive proteins from the training and benchmarking sets. The two distributions are broadly similar and are concentrated at relatively short signal-peptide lengths, with a right-skewed tail containing a small number of longer signal peptides.

<img width="3246" height="1750" alt="sp_length_distribution_final" src="https://github.com/user-attachments/assets/561947b6-696f-4d64-94b3-0cece8129e1f" />

| Statistic | Training SPs | Benchmarking SPs |
|---|---:|---:|
| Number of proteins | 882 | 221 |
| Mean length | 22.97 aa | 22.95 aa |
| Median length | 22 aa | 22 aa |
| Standard deviation | 6.09 aa | 5.64 aa |
| Minimum length | 14 aa | 14 aa |
| Maximum length | 83 aa | 64 aa |


### 3. Amino-acid composition comparison

The amino-acid composition of the **training-set signal peptides** is compared with the Swiss-Prot background frequencies used by the analysis script. Amino acids are ordered into physicochemical groups to make compositional differences easier to interpret.

The signal peptides show strong enrichment of hydrophobic/aliphatic residues, particularly leucine and alanine, while several charged residues occur less frequently than in the Swiss-Prot background. This pattern is consistent with the hydrophobic core expected in classical signal peptides.

<img width="3694" height="1779" alt="aa_composition_grouped" src="https://github.com/user-attachments/assets/cce05f36-e6c5-4947-9551-77e0b435a39c" />


**Purpose:** Examine biochemical properties of signal peptides, particularly the enrichment of hydrophobic amino acids associated with their membrane-targeting function.


### 4. Taxonomic Distribution 

Kingdom composition is shown as a percentage within each dataset split. Training and benchmarking have very similar broad taxonomic composition, with Metazoa representing the largest group, followed by Fungi and Plants.

<img width="3690" height="2805" alt="taxonomic_classification" src="https://github.com/user-attachments/assets/0f85f29f-8ffc-4158-bf85-4b28439f565c" />

**Purpose:** Identify taxonomic representation and possible sampling biases.

The figure summarizes positive and negative proteins together and does not independently establish kingdom-specific differences in signal peptide biology.

### 5. Cleavage-site sequence logos

Sequence logos were generated separately for SP-positive proteins in the training and benchmarking datasets. For every positive sequence, a 15-residue window was extracted around the annotated cleavage boundary:

`-13 ... -3 -2 -1 | +1 +2`

<img width="4470" height="3947" alt="cleavage_site_sequence_logos_qc" src="https://github.com/user-attachments/assets/704bbe8c-9eef-4720-8dbf-fe4523be3fa7" />


The cleavage event occurs between positions **-1 and +1**, so there is no position 0. Letter height represents information content in bits: larger letters indicate stronger residue conservation at that position.

**Biological interpretation:**

The sequence logos reveal characteristic amino acid preferences around signal peptide cleavage sites.

Small residues, particularly alanine, are strongly represented at position −1, while positions −3 and −1 show patterns consistent with the known signal peptidase cleavage-site preferences.

Upstream positions also exhibit enrichment of hydrophobic residues.

The training and benchmarking logos display broadly similar sequence characteristics.




## Additional Exploration of Extended Metadata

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

## Relevance to Stage 4 — Machine Learning

Stage 3 prepares the corrected data for signal peptide classification.

Important considerations for Stage 4 include:

**Class imbalance:** Positive sequences make up a relatively small proportion of the dataset.

**Independent benchmarking:** Benchmark data should remain separate from model selection and hyperparameter tuning.

**Cross-validation:** Existing training fold assignments should be preserved.

**Sequence quality:** The excluded sequence `P02809` should not reappear in training inputs or derived feature matrices.

**False-positive analysis:** Investigate whether negatives with N-terminal TM regions have elevated false-positive rates.

**False-negative analysis:** Examine which genuine signal peptides are missed by the classifier and whether they have unusual sequence properties.

These analyses can help connect predictive performance with biological sequence characteristics.

## Tools and Libraries

The analyses were developed in Google Colab with Python.

Principal libraries:

- `pandas` — DataFrames, data inspection, and metadata analysis.
- `NumPy` — Numerical operations.
- `Matplotlib` — Figure generation.
- `Seaborn` — Statistical visualization.
- `Biopython` — FASTA parsing and sequence handling.
- `Logomaker` — Sequence-logo generation.

Earlier dataset preparation used UniProt protein annotations and MMseqs2 sequence clustering.

## Repository Outputs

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

## Reproducibility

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

## Conclusion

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


---------------------------------------------------
## Sequence Quality Control in detail

### Detection of Ambiguous Amino Acids

Signal peptide sequences were inspected for residues outside the 20 standard amino acids:

`ACDEFGHIKLMNPQRSTVWY`

The ambiguous residue `X` represents an unspecified amino acid and can affect sequence-based biological analyses.

Non-standard residues were investigated before deciding whether a protein should be excluded.

### Investigation of P02809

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

### Investigation of the MMseqs2 Cluster

The original MMseqs2 clustering results were examined to identify related sequences.

The cluster associated with `P02809` contained:

- `P02809`
- `P02808`

Although `P02808` did not contain ambiguous residues, it was not used as a replacement because the required metadata and its eligibility for inclusion in the final dataset had not been established.

Replacing a cluster representative without adequately validating the replacement could introduce inconsistencies between the sequence files, annotations, and dataset partitions.

**Final decision:** Exclude `P02809` without replacing it.

The original MMseqs2 clustering outputs were preserved for provenance.

### Investigation of Q27972

The benchmarking protein `Q27972` was also found to contain an ambiguous residue within its annotated signal peptide.

However, this protein contained only one such residue, located outside the cleavage-site window selected for sequence-logo analysis.

Unlike `P02809`, its signal peptide was not extensively ambiguous.

**Final decision:** Retain `Q27972` in the benchmarking dataset.

For amino acid composition analysis, ambiguous residues were excluded from the frequency denominator.

###  Quality-Control Correction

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

### Validation After Correction

Accession-set consistency checks confirmed that:

- Corrected positive training FASTA and extended TSV files contain identical accession sets.
- Corrected combined training FASTA and cross-validation metadata contain identical accession sets.
- Corrected combined training FASTA and the training partition of the master dataset contain identical accession sets.

All three checks returned `True`.

The corrected datasets are therefore consistent at the accession-set level.

