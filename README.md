# HD Stage-Specific Biomarker Discovery

### A Machine Learning Approach Integrating Single-Cell and Bulk RNA Sequencing for Phase-Specific Molecular Signature Discovery in Huntington's Disease

## Overview

This repository contains the computational workflow and selected results from a postgraduate dissertation investigating stage-specific molecular signatures associated with Huntington's disease (HD).

The study integrates single-cell and bulk RNA sequencing datasets from induced pluripotent stem cell (iPSC) models and post-mortem brain samples to characterize transcriptional alterations across different disease stages.

**Integrating single-cell and bulk RNA sequencing provides complementary perspectives on disease-associated molecular changes.** Single-cell RNA sequencing enables the investigation of cellular heterogeneity and cell-type-specific transcriptional alterations, whereas bulk RNA sequencing captures broader expression patterns across tissue samples. Combining these approaches helps connect cell-level molecular findings with tissue-level expression profiles and provides a more comprehensive understanding of HD-associated changes.

The primary objective is to identify shared and phase-specific molecular signatures and investigate their predictive potential using machine learning-based feature selection and classification approaches.

## Project Workflow

The following workflow illustrates the major stages of the computational analysis, from data acquisition and preprocessing to molecular signature discovery, machine learning and biological interpretation.

![Project Workflow](workflow.png)

## Research Objectives

1. Identify genes associated with Huntington's disease in iPSC-derived and post-mortem datasets.
2. Integrate single-cell and bulk RNA sequencing approaches to leverage their complementary advantages, combining cell-type-specific resolution with broader tissue-level gene expression profiles.
3. Characterize transcriptional alterations across different stages of HD progression.
4. Identify shared and stage-specific molecular signatures through comparative gene analysis.
5. Develop machine learning models to identify optimal gene features and evaluate their ability to distinguish HD-associated expression profiles.
6. Interpret the biological relevance of identified signatures through functional enrichment and protein-protein interaction analysis.

## Datasets

Four publicly available datasets were obtained from the NCBI Gene Expression Omnibus (GEO).

| Model | Dataset | Data type | Sample information |
|---|---|---|---|
| iPSC | GSE138525 | scRNA-seq | 86 HD, 86 controls |
| Post-mortem | GSE242197 | scRNA-seq | 46 HD, 19 controls |
| iPSC | GSE97100 | Bulk RNA-seq | 8 HD, 4 controls |
| Post-mortem | GSE64810 | Bulk RNA-seq | 29 HD, 49 controls |

*Sample numbers are reported from the dissertation dataset summary.*

Raw sequencing data and large intermediate expression files are not included in this repository. The original datasets can be accessed through their GEO accession numbers.

## Methodology

### 1. Single-Cell RNA Sequencing Analysis

Single-cell RNA sequencing datasets were analyzed separately for iPSC-derived and post-mortem samples.

The analysis involved:

- Quality control and filtering of low-quality cells.
- Normalization and preprocessing of expression data.
- Dimensionality reduction and cellular clustering.
- Characterization of transcriptional profiles across disease stages.
- Identification of disease-associated differentially expressed genes.

The post-mortem dataset included different neuropathological grades of Huntington's disease (HDJ and HD1–HD4), enabling investigation of stage-associated transcriptional alterations.

### 2. Bulk RNA Sequencing Analysis

Bulk RNA sequencing datasets from iPSC-derived and post-mortem samples were processed for comparative gene expression analysis.

Differential expression analysis was performed to identify genes associated with HD and to characterize expression changes across the available sample groups.

The bulk datasets provided complementary tissue-level expression information, allowing the molecular findings from single-cell analyses to be examined in a broader expression context.

### 3. Functional Enrichment Analysis

Identified differentially expressed genes were subjected to functional enrichment analysis to investigate their biological relevance.

The analysis included:

- Gene Ontology (GO) enrichment.
- KEGG pathway enrichment.
- Identification of stage-associated biological processes and molecular functions.

### 4. Shared Gene Analysis

Comparative gene analysis was performed to investigate overlapping and stage-specific molecular signatures across iPSC and post-mortem disease stages.

Genes shared between different stages were examined to identify potentially conserved molecular alterations associated with HD progression.

Protein-protein interaction (PPI) networks were also investigated using STRING and Cytoscape to explore relationships among identified genes and their potential biological roles.

### 5. Machine Learning-Based Feature Selection and Classification

Machine learning analysis was conducted separately for three disease phases based on the availability of corresponding bulk RNA sequencing data:

- **iPSC:** Early-stage molecular signature discovery.
- **HD3:** Intermediate-stage molecular signature discovery.
- **HD4:** Late-stage molecular signature discovery.

Boruta, LASSO and Elastic Net were employed for feature selection to identify optimal gene sets associated with Huntington's disease.

The selected molecular features were subsequently evaluated using classification algorithms, including:

- Random Forest
- Support Vector Machine (SVM)
- XGBoost
- Multilayer Perceptron (MLP)
- Ensemble approaches

Leave-One-Out Cross-Validation (LOOCV) was used to evaluate model performance, considering the relatively limited sample sizes.

Performance was assessed using ROC-AUC and confusion matrices.

### 6. Biological Interpretation of Optimal Genes

The optimal gene sets identified through machine learning were further investigated to understand their biological relevance.

This included:

- Cell-type expression analysis of selected genes.
- Functional enrichment analysis of optimal gene sets.
- PPI network construction and interpretation.
- Comparative interpretation of molecular alterations across early, intermediate and late disease phases.

## Key Findings

The machine learning analysis identified distinct molecular signatures across the three investigated phases.

| Phase | Best-performing model | ROC-AUC |
|-------|-----------------------|---------|
| iPSC  | MLP                   | 0.96    |
| HD3   | MLP                   | 0.92    |
| HD4   | Ensemble              | 0.89    |

The biological interpretation of the optimal gene sets suggested a progressive shift in molecular alterations:

- **Early phase (iPSC):** Neuronal developmental dysfunction, cytoskeletal organization and focal adhesion-related processes.
- **Intermediate phase (HD3):** Cellular stress responses, metal-ion homeostasis and proteostasis-related processes.
- **Late phase (HD4):** Microtubule organization, calcium signalling and neuronal structural dysfunction.

The study also identified shared molecular features across different disease stages, including **PRNP**, which was present in the intersection of all six investigated phases.

## Repository Structure

```text
HD-Stage-Specific-Biomarker-Discovery/
│
├── README.md
├── workflow.png
│
├── scripts/
│   ├── 01_single_cell_analysis/
│   ├── 02_bulk_rna_seq/
│   ├── 03_functional_enrichment/
│   ├── 04_shared_gene_analysis/
│   └── 05_machine_learning_integration/
│
├── results/
│   ├── 01_single_cell_analysis/
│   ├── 02_bulk_rna_seq/
│   ├── 03_functional_enrichment/
│   ├── 04_shared_gene_analysis/
│   └── 05_machine_learning_integration/
│
└── references/
```

Scripts are organized according to the corresponding analysis stage. Selected figures and tables generated during each analysis are maintained in the matching results directories.

## Tools and Technologies

- **Programming:** R
- **Single-cell analysis:** Seurat
- **Differential expression:** DESeq2 and marker-based analysis
- **Functional enrichment:** Gene Ontology and KEGG
- **PPI analysis:** STRING and Cytoscape
- **Machine learning:** Boruta, LASSO, Elastic Net, Random Forest, SVM, XGBoost and MLP
- **Model evaluation:** LOOCV, ROC-AUC and confusion matrices

## Reproducibility and Data Availability

The analysis scripts and selected outputs are provided to document the computational workflow.

Raw datasets are publicly available through NCBI GEO:

- [GSE138525](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138525)
- [GSE242197](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE242197)
- [GSE97100](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE97100)
- [GSE64810](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE64810)

Software versions, package dependencies and execution instructions can be documented alongside the corresponding scripts.

## Limitations

The availability of bulk RNA sequencing data for individual disease stages was limited. Relatively small sample sizes also affected the stability and generalizability of machine learning models, particularly in later disease stages.

Further validation using larger independent cohorts and experimental approaches is required.

## Project Status

Completed postgraduate dissertation project. Repository documentation and organization are being prepared for public release.

## Author

**Mirshad**

MSc Bioinformatics  
Central University of Punjab, Bathinda
