# Stage 1 — Protein Data Collection from UniProtKB

**Laboratory of Bioinformatics 2 | Group 13**

## 1. Project Overview

The aim of this stage is to construct positive and negative datasets of eukaryotic proteins for subsequent development and evaluation of signal peptide (SP) prediction methods.

Protein sequences, taxonomic information, and experimentally supported annotations were retrieved from **UniProtKB/Swiss-Prot** using the UniProt REST API.

Two datasets were generated:

- **Positive dataset:** Proteins containing experimentally supported signal peptides with known cleavage positions.
- **Negative dataset:** Proteins without annotated signal peptides and with experimentally supported subcellular localization annotations.

The datasets were exported as TSV files containing protein metadata and FASTA files containing complete amino acid sequences. Extended TSV files were also generated for further analysis.

## 2. Data Source and Selection Criteria

**Data source:** [UniProtKB](https://www.uniprot.org/)

**API endpoint:** `https://rest.uniprot.org/uniprotkb/search`

**Retrieval format:** JSON

**Batch size:** 500 records per request

### 2.1 Common Selection Criteria

The following filters were applied to both datasets:

| Criterion | UniProt query | Purpose |
|---|---|---|
| Eukaryotic proteins | `taxonomy_id:2759` | Restrict proteins to Eukaryota |
| Reviewed entries | `reviewed:true` | Select manually reviewed UniProtKB/Swiss-Prot records |
| Non-fragment proteins | `fragment:false` | Exclude annotated sequence fragments |
| Minimum protein length | `length:[40 TO *]` | Include proteins of at least 40 amino acids |
| Protein-level evidence | `existence:1` | Select proteins with evidence at protein level |

### 2.2 Positive Dataset

The positive dataset was initially retrieved using the UniProt query condition:

`ft_signal:*`

This selects proteins containing annotated signal peptide features.

Each retrieved protein was subsequently evaluated using the `check_positive()` function.

A protein was retained only when its signal peptide satisfied the following conditions:

- The feature was annotated as `Signal`.
- It was not described as `not cleaved`.
- Both start and end coordinates were exact.
- The signal peptide length was at least 14 amino acids.
- The signal peptide feature contained experimental evidence code `ECO:0000269`.

The end position of the accepted signal peptide was recorded as its annotated cleavage position.

### 2.3 Negative Dataset

The negative dataset was retrieved using:

`NOT (ft_signal:*)`

In addition, each protein was required to have experimentally supported localization in at least one of the following cellular compartments:

| Cellular compartment | UniProt subcellular location ID |
|---|---|
| Cytosol | `SL-0091` |
| Nucleus | `SL-0191` |
| Mitochondrion | `SL-0173` |
| Plastid | `SL-0209` |
| Peroxisome | `SL-0204` |
| Cell membrane | `SL-0039` |

The query used `cc_scl_term_exp` to select proteins with experimentally supported subcellular localization annotations.

For every retrieved negative protein, transmembrane annotations were also examined.

A protein was assigned `n_terminal_tm = True` if it contained an annotated transmembrane region starting between residues 1 and 90, with exact start and end coordinates.

Proteins with and without such regions were retained in the negative dataset.

## 3. Data Collection and Processing

The data collection workflow was implemented in Python using the `requests` and `pandas` libraries.

The UniProt REST API was queried in batches of 500 protein records. Pagination was handled through the HTTP `Link` response header to retrieve subsequent batches.

A reusable HTTP session with automatic retries was configured to improve reliability in case of temporary server errors.

Retrieved JSON records were processed to extract protein accession numbers, organism names, taxonomic lineages, protein lengths, and relevant sequence annotations.

Organisms were classified into four broad categories:

- `Metazoa`
- `Fungi`
- `Plants` (Viridiplantae)
- `Other`

The final datasets were organized into pandas DataFrames and exported in TSV and FASTA formats.

## 4. Generated Datasets

<Positive protein count: INSERT COUNT>

<Negative protein count: INSERT COUNT>

### 4.1 Required Output Files

| File | Description |
|---|---|
| `positive_proteins.tsv` | Metadata for experimentally supported signal peptide proteins |
| `positive.fasta` | Complete amino acid sequences of positive proteins |
| `negative_proteins.tsv` | Metadata for proteins in the negative dataset |
| `negative.fasta` | Complete amino acid sequences of negative proteins |

**Positive TSV columns:**

| Column | Description |
|---|---|
| `accession` | UniProt accession number |
| `organism` | Scientific organism name |
| `kingdom` | Broad taxonomic category |
| `protein_length` | Length of the complete protein sequence |
| `cleavage_pos` | Annotated signal peptide end position |

**Negative TSV columns:**

| Column | Description |
|---|---|
| `accession` | UniProt accession number |
| `organism` | Scientific organism name |
| `kingdom` | Broad taxonomic category |
| `protein_length` | Length of the complete protein sequence |
| `n_terminal_tm` | Whether a qualifying transmembrane region starts within residues 1–90 |

### 4.2 Extended Output Files

Two additional files were generated to preserve information useful for subsequent analysis.

**`positive_proteins_extended.tsv`** contains the required positive metadata together with:

- `sp_length`: Signal peptide length recorded during processing
- `sp_sequence`: N-terminal sequence extracted up to the annotated cleavage position
- `taxon_id`: NCBI taxonomy identifier
- `lineage`: Taxonomic lineage

**`negative_proteins_extended.tsv`** contains the required negative metadata together with:

- `tm_start_pos`: Start position of the selected N-terminal transmembrane region
- `tm_end_pos`: End position of the selected region
- `tm_length`: Length of the selected region
- `tm_sequence`: Amino acid sequence of the selected region
- `taxon_id`: NCBI taxonomy identifier
- `lineage`: Taxonomic lineage

For negative proteins without a qualifying N-terminal transmembrane region, the corresponding TM information fields are left empty.

## 5. Data Validation

Basic quality-control checks were performed to examine the consistency of the collected datasets.

| Validation | Purpose |
|---|---|
| FASTA–TSV count comparison | Verify that sequence and metadata record counts agree |
| Duplicate accession check | Detect repeated proteins within each dataset |
| N-terminal TM position check | Verify that selected TM start positions do not exceed residue 90 |

The duplicate accession checks returned zero duplicates for both datasets.

The maximum annotated N-terminal TM start position among negative proteins flagged as having a qualifying TM region was 90.

## 6. Files and Reproducibility

**Notebook:** `01_Data_collection_KM.ipynb`

**Python dependencies:**

- `requests`
- `pandas`

The notebook contains the UniProtKB queries, protein selection functions, metadata extraction, TSV/FASTA export procedures, and dataset validation checks.

The data collection process can be repeated by running the notebook from the beginning with an internet connection.

**Note:** UniProtKB annotations and records may change over time. Consequently, rerunning the same queries at a later date may produce different dataset sizes or annotations.
