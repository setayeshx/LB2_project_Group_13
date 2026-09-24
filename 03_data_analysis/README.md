# Data Analysis and Visualization 

**Objective:** Understand the structure and characteristics of the dataset.

The data visualization step provides insights into the characteristics of the positive ($SP^+$) and negative ($SP^-$) protein datasets used in this study. All plots were generated in Python using **matplotlib**, **seaborn**, and **logomaker**.

---

### a. Analyses

- **Taxonomic Distribution:** Kingdom and species distributions for training and benchmarking datasets were analyzed to evaluate sampling representation across major taxonomic groups.  
- **Sequence Length:** Full-length protein sequence distributions were compared between dataset splits ($SP^+$ vs $SP^-$ across training and benchmarking).  
- **Signal Peptide (SP) Length:** Length distributions of SPs in the positive dataset were analyzed across training and benchmarking sets.  
- **Amino Acid Composition:** Residue composition of SPs was compared directly against the official SwissProt background distribution.  
- **Sequence Logos:** Cleavage site motifs of SPs were visualized using Shannon Information content (Bits), highlighting conserved positional rules surrounding the cleavage site.

---

### b. Plot Summary

| Plot Type | Dataset | Filename | Description |
|:-----------:|:--------:|:----------:|:-------------:|
| Pie Chart | Training | [t_kingdom.pdf](visualization/t_kingdom.pdf) / [t_kingdom.png](visualization/t_kingdom.png) | Kingdom distribution of training sequences |
| Pie Chart | Benchmarking | [b_kingdom.pdf](visualization/b_kingdom.pdf) / [b_kingdom.png](visualization/b_kingdom.png) | Kingdom distribution of benchmarking sequences |
| Pie Chart | Training | [t_species.pdf](visualization/t_species.pdf) / [t_species.png](visualization/t_species.png) | Species distribution of training sequences |
| Pie Chart | Benchmarking | [b_species.pdf](visualization/b_species.pdf) / [b_species.png](visualization/b_species.png) | Species distribution of benchmarking sequences |
| Boxplot | All | [Seq_length_TB_box.pdf](visualization/Seq_length_TB_box.pdf) / [Seq_length_TB_box.png](visualization/Seq_length_TB_box.png) | Full protein sequence length comparison across splits |
| Histogram | Positive | [SP_length_hist.pdf](visualization/SP_length_hist.pdf) / [SP_length_hist.png](visualization/SP_length_hist.png) | Signal peptide length distribution (Training vs Benchmarking) |
| Bar Plot | All | [residue_composition.pdf](visualization/residue_composition.pdf) / [residue_composition.png](visualization/residue_composition.png) | Amino acid composition: Training SP, Benchmarking SP, and SwissProt background |
| Sequence Logo | Positive Training | [logo_training.png](visualization/logo_training.png) | SP cleavage site logo for training set ($-13$ to $+2$) |
| Sequence Logo | Positive Benchmarking | [logo_benchmarking.png](visualization/logo_benchmarking.png) | SP cleavage site logo for benchmarking set ($-13$ to $+2$) |

**Note:** All plots and analyses are fully reproducible using the uploaded [03_data_analysis.ipynb](scripts/03_data_analysis.ipynb) notebook.

---

## Major Conclusions of Data Analysis

**Taxonomic Distribution:**
- **Kingdom distribution:** The dataset is exclusively comprised of *Eukaryota* (100.0% in both training and benchmarking splits).
- **Species distribution:** Heavily dominated by *Homo sapiens* (96.3% in training set, 100% in benchmarking set), with minor representation of model organisms (*Arabidopsis thaliana*, *Mus musculus*, *Saccharomyces cerevisiae*). Both splits share identical primary species representation.

**Protein Sequence Length:**
- **Distribution comparison:** Protein sequence lengths span from ~50 to >3,000 amino acids. The median protein length is virtually identical between training and benchmarking splits (~250–300 AAs), confirming that data splitting introduced no structural length bias.

**Signal Peptide Length:**
- The median signal peptide length is centered around **21–23 amino acid residues**, bounded between 15 and 50+ AAs, which perfectly matches biological expectations for eukaryotic signal peptides.

**Residue Composition:**
- **Apolar/Hydrophobic enrichment:** Non-polar amino acids—most notably **Leucine (L)** (~22% vs ~9.5% background) and **Alanine (A)** (~14% vs ~8% background)—are heavily enriched in SPs compared to SwissProt background.
- **Charge depletion:** Positively and negatively charged residues (**Lysine (K)**, **Glutamic Acid (E)**, **Aspartic Acid (D)**) are strongly underrepresented relative to the background.
- **Feature utility:** The high ratio of hydrophobic-to-charged residues provides a robust biological signal for downstream machine learning feature extraction.

**Sequence Logo:**
- **Hydrophobic Region:** A prominent hydrophobic core (high information content of hydrophobic residues like Leucine/Alanine) is clearly visible across positions $-13$ to $-6$.
- **Cleavage Site Motif:** High information conservation at position $-1$ (dominated by **Alanine (A)**) and position $-3$, strictly adhering to the classical $(-3, -1)$-rule for signal peptidase I cleavage.
- **Split Consistency:** Information content patterns between training and benchmarking logos are virtually identical, validating the quality of the dataset partition.
