# Data Analysis and Visualization 

**Objective:** Understand the structure and characteristics of the dataset.

The data visualization step provides insights into the characteristics of the positive ($SP^+$) and negative ($SP^-$) protein datasets used in this study. The plots were generated in Python using **matplotlib** and **seaborn**.

---

### a. Analyses

- **Taxonomic Distribution:** Kingdom and species distributions for both training and benchmarking datasets (as well as positive and negative subsets) were analyzed to ensure representative sampling across major eukaryotic groups.  
- **Sequence Length:** Distribution of full-length protein sequences was compared between positive ($SP^+$) and negative ($SP^-$) datasets, as well as between training and benchmarking subsets.  
- **Signal Peptide (SP) Length:** Length distributions of SPs in the positive dataset were analyzed for both training and benchmarking sequences.  
- **Amino Acid Composition:** Residue composition of SPs was compared against the official SwissProt background distribution.  
- **Sequence Logos:** Cleavage site motifs of SPs were visualized using Shannon Information content (Bits) via Logomaker / WebLogo, highlighting conserved positions.

---

### b. Plot Summary

| Plot Type | Dataset | Filename | Description |
|:-----------:|:--------:|:----------:|:-------------:|
| Pie & Bar | Training | [t_kingdom.pdf](visualization/t_kingdom.pdf) | Kingdom distribution of training sequences |
| Pie & Bar | Positive Training | [pos_t_kingdom.pdf](visualization/pos_t_kingdom.pdf) | Kingdom distribution of positive training sequences |
| Pie & Bar | Negative Training | [neg_t_kingdom.pdf](visualization/neg_t_kingdom.pdf) | Kingdom distribution of negative training sequences |
| Pie & Bar | Benchmarking | [b_kingdom.pdf](visualization/b_kingdom.pdf) | Kingdom distribution of benchmarking sequences |
| Pie & Bar | Positive Benchmarking | [pos_b_kingdom.pdf](visualization/pos_b_kingdom.pdf) | Kingdom distribution of positive benchmarking sequences |
| Pie & Bar | Negative Benchmarking | [neg_b_kingdom.pdf](visualization/neg_b_kingdom.pdf) | Kingdom distribution of negative benchmarking sequences |
| Pie & Bar | Training | [t_species.pdf](visualization/t_species.pdf) <br> [t_species_bar.pdf](visualization/t_species_bar.pdf) | Species distribution of training sequences |
| Pie & Bar | Positive Training | [pos_t_species.pdf](visualization/pos_t_species.pdf) <br> [pos_t_species_bar.pdf](visualization/pos_t_species_bar.pdf) | Species distribution of positive training sequences |
| Pie & Bar | Negative Training | [neg_t_species.pdf](visualization/neg_t_species.pdf) <br> [neg_t_species_bar.pdf](visualization/neg_t_species_bar.pdf) | Species distribution of negative training sequences |
| Pie & Bar | Benchmarking | [b_species.pdf](visualization/b_species.pdf) <br> [b_species_bar.pdf](visualization/b_species_bar.pdf) | Species distribution of benchmarking sequences |
| Pie & Bar | Positive Benchmarking | [pos_b_species.pdf](visualization/pos_b_species.pdf) <br> [pos_b_species_bar.pdf](visualization/pos_b_species_bar.pdf) | Species distribution of positive benchmarking sequences |
| Pie & Bar | Negative Benchmarking | [neg_b_species.pdf](visualization/neg_b_species.pdf) <br> [neg_b_species_bar.pdf](visualization/neg_b_species_bar.pdf) | Species distribution of negative benchmarking sequences |
| KDE Plot | All | [Seq_length_posneg.pdf](visualization/Seq_length_posneg.pdf) | Sequence length distribution: positives vs negatives |
| KDE Plot | All | [Seq_length_TB.pdf](visualization/Seq_length_TB.pdf) | Sequence length distribution: training vs benchmarking |
| KDE Plot | Positive | [Seq_length_pos.pdf](visualization/Seq_length_pos.pdf) | Sequence length of positives: training vs benchmarking |
| KDE Plot | Negative | [Seq_length_neg.pdf](visualization/Seq_length_neg.pdf) | Sequence length of negatives: training vs benchmarking |
| Boxplot | All | [Seq_length_posneg_box.pdf](visualization/Seq_length_posneg_box.pdf) | Sequence length comparison: positives vs negatives |
| Boxplot | All | [Seq_length_TB_box.pdf](visualization/Seq_length_TB_box.pdf) | Sequence length comparison: training vs benchmarking |
| Boxplot | Positive | [Seq_length_pos_box.pdf](visualization/Seq_length_pos_box.pdf) | Training vs benchmarking (positive dataset) |
| Boxplot | Negative | [Seq_length_neg_box.pdf](visualization/Seq_length_neg_box.pdf) | Training vs benchmarking (negative dataset) |
| Histogram | All | [Seq_length_posneg_hist.pdf](visualization/Seq_length_posneg_hist.pdf) | Sequence length probability distributions: positives vs negatives |
| Histogram | All | [Seq_length_TB_hist.pdf](visualization/Seq_length_TB_hist.pdf) | Sequence length probability distributions: training vs benchmarking |
| Histogram | Positive | [Seq_length_pos_hist.pdf](visualization/Seq_length_pos_hist.pdf) | Training vs benchmarking (positive dataset) |
| Histogram | Negative | [Seq_length_neg_hist.pdf](visualization/Seq_length_neg_hist.pdf) | Training vs benchmarking (negative dataset) |
| KDE | Positive | [SP_length_dist.pdf](visualization/SP_length_dist.pdf) | Signal peptide length distribution |
| Boxplot | Positive | [SP_length_box.pdf](visualization/SP_length_box.pdf) | Signal peptide length distribution |
| Histogram | Positive | [SP_length_hist.pdf](visualization/SP_length_hist.pdf) | SP length probability distribution |
| Bar Plot | All | [residue_composition.pdf](visualization/residue_composition.pdf) | Amino acid composition: Training, Benchmarking, SwissProt background |
| Sequence Logo | Positive | [t_logo.png](visualization/t_logo.png) | SP cleavage site logos Training |
| Sequence Logo | Positive | [b_logo.png](visualization/b_logo.png) | SP cleavage site logos Benchmarking |

**Note:** All plots and analyses are fully reproducible using the uploaded [03_data_analysis.ipynb](scripts/03_data_analysis.ipynb) notebook.

---

## Major Conclusions of Data Analysis

**Taxonomic Distribution:**
- **Kingdom distribution:** The overwhelming majority of entries belong to *Eukaryota* (specifically *Metazoa*, followed by *Viridiplantae* and *Fungi*). Training and benchmarking sets share a virtually identical taxonomic composition, confirming balanced partitioning.
- **Species distribution:** Most sequences originate from *Homo sapiens*, with minor representation from model organisms (*Arabidopsis thaliana*, *Mus musculus*, *Saccharomyces cerevisiae*). Both splits show consistent species proportions.

**Protein Sequence Length:**
- **Distribution comparison:** No statistically significant difference in sequence length was found between training ($T$) and benchmarking ($B$) sets, confirming that no split bias was introduced during dataset partition.
- **Positives vs. Negatives:** Positive ($SP^+$) proteins tend to skew shorter overall, whereas negative ($SP^-$) proteins display a broader distribution.
- **Classification utility:** Sequence length alone cannot be used as a primary feature to separate signal peptide proteins from non-signal peptide proteins.

**Signal Peptide Length:**
- The median SP length is centered around **20–25 amino acid residues**, matching standard biological expectations for N-terminal signal peptides.
- Signal peptides shorter than 14 residues were filtered out during quality control.

**Residue Composition:**
- **Apolar/Hydrophobic enrichment:** Non-polar amino acids (particularly **Leucine (L)**, **Alanine (A)**, and **Valine (V)**) are heavily enriched in the SP regions compared to the SwissProt background (Leucine occurs nearly double its baseline frequency).
- **Charge depletion:** Charged and polar residues are markedly underrepresented in SP regions compared to the background.
- **Feature engineering implications:** The hydrophobic core signature ($h$-region) and charged residue depletion provide strong discriminating features for machine learning prediction models.

**Sequence Logo:**
- **Hydrophobic Core:** A clear hydrophobic core is observed in positions $-15$ through $-5$ relative to the cleavage site.
- **Cleavage Site Motif:** Conserved small/uncharged residues at positions $-3$ and $-1$ follow the classic $(-3, -1)$-rule (predominantly **Alanine** at $-1$).
- **Partition Equivalence:** Training and benchmarking sequence logos demonstrate near-identical information content distributions, confirming consistency between datasets.
