# Stage 3 — Data analysis & visualization

**Objective**
understand the structure and characteristics of the dataset.

The data visualization step provides insights into the characteristics of the positive and negative protein datasets used in this study. The plots were generated in Python using matplotlib and seaborn.


The code is in `scripts/data_analysis_UPDATED.ipynb` and `scripts/stage3_updated.py`. It reads the new Stage 2 master dataset and the corrected Stage 1 sequences, and checks that the accessions, sequence lengths, and taxonomic fields line up.



## Dataset used

| Set | SP-positive | SP-negative | Total |
|---|---:|---:|---:|
| Training | 882 | 7,266 | 8,148 |
| Benchmarking | 221 | 1,816 | 2,037 |
| **Total** | **1,103** | **9,082** | **10,185** |

There are 446 distinct species labels across **all proteins**. *Homo sapiens* accounts for 2,725 proteins (26.8%). The kingdom-level counts are Metazoa 5,654; Fungi 2,609; Plants 1,705; and Other 217. These numbers describe the full dataset, not just the SP-positive class.

## Figures

The figures are saved in `visualization/` as PNG and PDF files:

- `SP_length_hist`: signal peptide length distributions.
- `Seq_length_TB_box`: full protein lengths, split by dataset and class.
- `residue_composition`: SP amino acid composition compared with the SwissProt background used by the script.
- `kingdom_dist`, `t_kingdom`, `b_kingdom`: kingdom-level distributions for the full dataset, training, and benchmarking.
- `species_dist`, `t_species`, `b_species`: species bar plots, including the number of unique species in their titles.
- `logo_training`, `logo_benchmarking`: sequence logos around the cleavage site (positions −13 to −1 and +1 to +2).

**Note on the training logo:** one protein, P02809 (*Macaca fascicularis*), contains an ambiguous amino acid (`X`) within the cleavage-site window. We left that window out of the logo, which uses 881 of the 882 training positives. The protein itself was **not removed** from the master dataset or FASTA. The benchmarking logo includes all 221 positive proteins.

These updated plots are bar plots for kingdom/species, not the pie charts described in the old README.
