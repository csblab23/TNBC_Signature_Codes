# Cross-Cohort Benchmarking and Prognostic Modelling in Triple-Negative Breast Cancer

A reproducible computational framework for benchmarking published prognostic gene signatures and identifying robust multi-gene prognostic models in triple-negative breast cancer (TNBC) using independent RNA-seq and microarray cohorts.

---

## Overview

This repository contains the R/Python scripts and supporting files used for the analyses presented in:

Cross-Cohort Benchmarking and Prognostic Modelling Reveal Reproducible Risk Signatures in Triple-Negative Breast Cancer

The study systematically evaluates published TNBC prognostic gene signatures across multiple independent transcriptomic cohorts and develops reproducible prognostic models through a cross-cohort gene-selection framework.

The repository is organised by figure to facilitate navigation and reproducibility. Each figure folder contains the scripts and, where applicable, supporting files used to generate the corresponding figures in the manuscript and supplementary materials.

It implements harmonized scoring, quality control, and meta-analysis strategies for both RNA-seq and microarray datasets, enabling robust cross-study comparisons. In addition, the pipeline supports the derivation of novel multi-gene prognostic signatures using survival-based feature selection, penalized Cox regression, master regulator inference (ARACNe–VIPER), and single-cell integration (Scissor), facilitating biologically interpretable and clinically relevant risk stratification in TNBC.

## Figure-wise Code

Each folder corresponds to a figure in the manuscript.

Scripts are named to indicate the corresponding analysis or figure panel wherever possible. Please refer to the individual scripts for input-file requirements, analysis parameters and output locations.

## Data Availability

The study uses publicly available transcriptomic and clinical datasets from TCGA, GEO, METABRIC and other independent TNBC cohorts, along with additional published resources.

Due to data access restrictions and file-size considerations, raw expression data and certain processed datasets may not be redistributed through this repository. The corresponding accession numbers and data sources are provided in the manuscript and supplementary materials.

Users should obtain the original datasets from their respective repositories and follow the applicable data-use conditions.

Reproducibility

The repository is organised to allow users to locate the code associated with each manuscript figure and reproduce the corresponding analyses.

## For reproducibility:

Use the specified input datasets and gene lists.

Follow the parameter settings provided in the scripts.

Maintain the specified package versions where available.

Run scripts from the appropriate figure directory.

Ensure that the required input files are available in the paths specified by each script.

Some analyses require substantial computational resources and may take longer depending on the dataset size and hardware.

## Citation

If you use this repository or the associated analyses, please cite the corresponding manuscript:

[Insert manuscript citation once published]

## Contact

For questions regarding the code or analyses, please contact the corresponding authors listed in the manuscript.
