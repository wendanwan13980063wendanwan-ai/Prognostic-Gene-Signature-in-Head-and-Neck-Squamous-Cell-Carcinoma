# RNA Modification Writer-Associated Molecular Subtypes and a Prognostic Gene Signature in Head and Neck Squamous Cell Carcinoma

## Overview

This repository contains the R scripts used for the bioinformatics analyses presented in the study entitled "RNA Modification Writer-Associated Molecular Subtypes and a Prognostic Gene Signature in Head and Neck Squamous Cell Carcinoma."

The study aimed to identify RNA modification writer-associated molecular subtypes and develop a prognostic gene signature (RMScore) for patients with head and neck squamous cell carcinoma (HNSCC). 
Multiple bioinformatics approaches were employed to investigate molecular subtypes, prognostic characteristics, tumor immune microenvironment features, and the predictive prognostic of the proposed signature.

The R scripts provided in this repository cover data acquisition and preprocessing, molecular subtype identification, prognostic model construction, RMScore calculation, immune infiltration analysis, and external validation.

## Repository Structure

The repository contains 13 R scripts covering the major analytical procedures of this study.

|   Script |   Description |
| Code 1 | TCGA-HNSCC data acquisition, preprocessing, and construction of training and internal validation cohorts |
| Code 2 | Expression analysis of RNA modification writer genes |
| Code 3 | TCGA-HNSCC three-dimensional PCA and related analyses |
| Code 4 | Correlation network analysis |
| Code 5 | Consensus clustering and molecular subtype identification |
| Code 6 | CIBERSORT immune infiltration, ESTIMATE-based tumor purity, immune checkpoint, and immune-related gene analyses |
| Code 7 | Differentially expressed gene analysis between molecular subtypes |
| Code 8 | Univariate Cox regression analysis of differentially expressed genes |
| Code 9 | LASSO regression, multivariable Cox regression, and prognostic model construction |
| Code 10| Clinical and pathological factor-related analyses |
| Code 11| External validation using the GSE42743 dataset |
| Code 12| External validation using the GSE41613 dataset |
| Code 13| Immunotherapy-related analysis using the GSE91061 dataset |

The descriptions above summarize the main purposes of the scripts. Please refer to the individual R files for detailed analytical procedures.

Data Availability

All datasets used in this study were obtained from publicly available resources, including:

The Cancer Genome Atlas (TCGA): TCGA-HNSC cohort.
Gene Expression Omnibus (GEO): GSE42743, GSE41613, and GSE91061.
IMvigor210 cohort: An immunotherapy-related cohort used for external evaluation.

The datasets can be accessed through their respective public repositories and data portals.

TCGA: https://portal.gdc.cancer.gov/
GEO: https://www.ncbi.nlm.nih.gov/geo/
IMvigor210: "IMvigor210CoreBiologies" package of R

Analysis Workflow
1.The overall analytical workflow includes the following major steps:
2.Data acquisition and preprocessing: Collection and preprocessing of TCGA-HNSCC transcriptomic and clinical data, followed by cohort preparation.
3.RNA modification writer analysis: Evaluation of RNA modification writer gene expression and correlation patterns.
4.Consensus clustering: Identification of distinct molecular subtypes based on RNA modification writer expression profiles.
5.Differential expression and functional enrichment: Identification and functional characterization of subtype-associated differentially expressed genes.
6.Prognostic model construction: Selection of prognostic genes using univariate Cox regression, LASSO regression, and multivariable Cox regression.
7.RMScore calculation and risk stratification: Calculation of individual patient risk scores and classification into high- and low-RMScore groups.
8.Tumor microenvironment analysis: Evaluation of immune cell infiltration, tumor purity, immune checkpoint expression, and immune-related features.
9.External validation: Evaluation of the prognostic signature using independent GEO cohorts.
10.Immunotherapy-related evaluation: Investigation of the potential predictive value of RMScore in immunotherapy-related cohorts.

Software and Packages
All analyses were performed using R (version 4.6.1).
The scripts utilize various R and Bioconductor packages for data preprocessing, statistical analysis, survival analysis, visualization, functional enrichment, and immune infiltration analysis.
The specific packages and their required versions are indicated in the corresponding R scripts where applicable.

Contact
For questions regarding the code or analytical procedures, please contact the corresponding author of the study or submit an issue through this GitHub repository.

License
The code is publicly available for research and academic purposes. Please refer to the repository license for the applicable terms of use.

For questions regarding the code or analytical procedures, please contact the corresponding author of the study or submit an issue through this GitHub repository.

