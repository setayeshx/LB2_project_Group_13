# Stage 3 — Data analysis & visualization

## Objective

The aim of Stage 3 is to understand the structure and characteristics of the final dataset before model development. The analysis compares the training and benchmarking splits, SP-positive and SP-negative proteins, taxonomic composition, signal-peptide properties, amino-acid composition, and cleavage-site conservation.

The plots were generated in Python using `matplotlib`, `seaborn`, and `logomaker`.

The analysis code is in `scripts/data_analysis_UPDATED.ipynb` and `scripts/stage3_updated.py`. It reads the corrected Stage 2 master dataset together with the corrected Stage 1 FASTA files and verifies that accessions, sequence lengths, and taxonomic metadata are consistent.

## Dataset used

| Set | SP-positive | SP-negative | Total |
|---|---:|---:|---:|
| Training | 882 | 7,266 | 8,148 |
| Benchmarking | 221 | 1,816 | 2,037 |
| **Total** | **1,103** | **9,082** | **10,185** |

There are 446 distinct species labels across **all proteins**. *Homo sapiens* accounts for 2,725 proteins (26.8%). At kingdom level, the complete dataset contains 5,654 Metazoa, 2,609 Fungi, 1,705 Plants, and 217 proteins assigned to Other.

## Visual analysis

### 1. Protein length distributions

Training and benchmarking are shown separately. Within each split, SP-positive and SP-negative proteins are normalized within their own class so that the much larger negative class does not dominate the comparison.

The displayed range is limited to 0–2000 amino acids for readability; proteins longer than this remain in the dataset.

![Protein length distributions](visualization/updated_protein_lengths.png)

### 2. Signal peptide length distribution

Signal-peptide length is defined only for SP-positive proteins, so this figure compares the positive proteins from the training and benchmarking sets. The two distributions are broadly similar and are concentrated at relatively short signal-peptide lengths, with a right-skewed tail containing a small number of longer signal peptides.

![Signal peptide length](visualization/updated_SP_lengths.png)

### 3. Amino-acid composition of signal peptides

The amino-acid composition of the **training-set signal peptides** is compared with the Swiss-Prot background frequencies used by the analysis script. Amino acids are ordered into physicochemical groups to make compositional differences easier to interpret.

The signal peptides show strong enrichment of hydrophobic/aliphatic residues, particularly leucine and alanine, while several charged residues occur less frequently than in the Swiss-Prot background. This pattern is consistent with the hydrophobic core expected in classical signal peptides.

![Amino acid composition](visualization/lecture_AA_composition.png)

### 4. Kingdom composition

Kingdom composition is shown as a percentage within each dataset split. Training and benchmarking have very similar broad taxonomic composition, with Metazoa representing the largest group, followed by Fungi and Plants.

![Kingdom composition](visualization/updated_kingdom_all.png)

### 5. Species composition

The most common species are compared between training and benchmarking as percentages within each split. The remaining species are grouped as `Other species`. The similarity of the bars across the two splits provides a visual check that the benchmark set retains a taxonomic composition comparable to the training set.

![Species composition](visualization/updated_species.png)

### 6. Cleavage-site sequence logos

Sequence logos were generated separately for SP-positive proteins in the training and benchmarking datasets. For every positive sequence, a 15-residue window was extracted around the annotated cleavage boundary:

`-13 ... -3 -2 -1 | +1 +2`

The cleavage event occurs between positions **-1 and +1**, so there is no position 0. Letter height represents information content in bits: larger letters indicate stronger residue conservation at that position.

#### Training set

The training logo contains 881 valid cleavage-site windows. One of the 882 training positives was excluded from the logo because its cleavage-site window contains an ambiguous amino acid (`X`). The protein itself remains in the master dataset and FASTA files.

![Training cleavage-site logo](visualization/logo_training.png)

#### Benchmarking set

All 221 benchmarking positives produced valid cleavage-site windows and were included in the benchmarking logo.

![Benchmarking cleavage-site logo](visualization/logo_benchmarking.png)

The two logos show similar positional patterns around the cleavage boundary, providing an additional visual check that the training and benchmarking positive sets preserve comparable cleavage-site characteristics.

## Current visualization outputs

The main Stage 3 figures are saved in `visualization/`:

- `updated_protein_lengths.png` — protein-length distributions for SP-positive and SP-negative proteins, shown separately for training and benchmarking.
- `updated_SP_lengths.png` — signal-peptide length distributions for training and benchmarking positives.
- `lecture_AA_composition.png` — training signal-peptide amino-acid composition compared with the Swiss-Prot background.
- `updated_kingdom_all.png` — kingdom composition of training and benchmarking datasets.
- `updated_species.png` — species composition of training and benchmarking datasets.
- `logo_training.png` — training cleavage-site sequence logo.
- `logo_benchmarking.png` — benchmarking cleavage-site sequence logo.

Additional CSV files produced by the notebook contain the numerical values underlying selected plots.

## Cleavage-logo exclusion note

Protein `P02809` (*Macaca fascicularis*) contains an ambiguous amino acid (`X`) within the cleavage-site window. Its cleavage window is therefore excluded from the training sequence logo, giving **881 valid windows from 882 training positives**. This sequence is **not removed** from the master dataset or the positive FASTA file. The benchmarking logo contains all **221** positive proteins.
