# Causal Analysis of Treatment Effects in Lower-Grade Gliomas

## Overview

This repository contains a comprehensive R-based analysis pipeline for estimating time-varying causal treatment effects of radiotherapy and chemotherapy on survival outcomes in lower-grade gliomas (WHO grades 2-3). The pipeline implements the Causal Analysis of Survival Trajectories (CAST) framework, which synthesizes horizon-specific causal effect estimates into smooth temporal curves while accounting for between-horizon covariances.

### Key Features

- **Causal Inference Methods**: Causal survival forests with propensity score weighting
- **Time-Varying Effects**: CAST framework for temporal treatment effect visualization
- **Robust Data Handling**: Multiple imputation (m=20) with Rubin's rules
- **Comprehensive Validation**: Refutation tests, E-value sensitivity analysis, and subgroup analyses
- **Multiple Cohorts**: Analysis of TCGA and CGGA datasets across six treatment-outcome scenarios

## Installation

### Prerequisites

- R (>= 4.0.0)
- RStudio (recommended for interactive use)

### Setup

1. Clone this repository:
```bash
git clone [repository-url]
cd Updated_glioma_analysis
```

2. Install required R packages:
```bash
Rscript install_packages.R
```

## Quick Start

To run all analysis scenarios:

```bash
Rscript run_all_scenarios.R
```

This executes six analysis scenarios:
- **TCGA Radiotherapy → Overall Survival (OS)**
- **TCGA Radiotherapy → Progression-Free Survival (PFS)**
- **TCGA Chemotherapy → Overall Survival (OS)**
- **TCGA Chemotherapy → Progression-Free Survival (PFS)**
- **CGGA Radiotherapy → Overall Survival (OS)**
- **CGGA Chemotherapy → Overall Survival (OS)**

## Running Individual Analyses

### Run All Scenarios
```bash
Rscript run_all_scenarios.R
```

### Run CGGA Scenarios Only
```bash
Rscript run_cgga_scenarios.R
```

### Run Individual Scenario
Navigate to the specific scenario directory and run:
```bash
cd TCGA_analysis/TCGA_Chemotherapy_OS
Rscript run_analysis.R
```

Available scenarios:
- `TCGA_analysis/TCGA_Radiotherapy_OS/`
- `TCGA_analysis/TCGA_Radiotherapy_PFS/`
- `TCGA_analysis/TCGA_Chemotherapy_OS/`
- `TCGA_analysis/TCGA_Chemotherapy_PFS/`
- `CGGA_analysis/CGGA_Radiotherapy_OS/`
- `CGGA_analysis/CGGA_Chemotherapy_OS/`

## Data Preprocessing

The pipeline includes comprehensive data cleaning and preprocessing:

1. **Missing Value Detection**: Identifies explicit NA values and "unknown" entries
2. **Column Filtering**: Removes columns with >25% missing values
3. **Critical Variable Validation**: Ensures complete data for:
   - Survival time (`PFSmonths` or `OSmonths`)
   - Survival indicator (`PFSre` or `OSre`)
   - Treatment variable (`Radiotherapy` or `Chemotherapy`)
4. **Multiple Imputation**: Cascaded approach:
   - Primary: missForest (Random Forest imputation)
   - Secondary: MICE with m=20 imputations (Rubin's rules)
   - Fallback: Median/mode imputation
5. **Landmark Analysis**: 6-month landmark to address immortal time bias
6. **Missingness Reports**: Detailed reports saved to `Missing Data/` folder

## Analysis Pipeline

Each scenario runs a complete analysis pipeline:

1. **Data Cleaning**: Remove high-missingness columns and validate critical variables
2. **Data Imputation**: Multiple imputation (m=20) with Rubin's rules
3. **Landmark Analysis**: 6-month landmark to mitigate immortal time bias
4. **Train/Test Split**: Stratified sampling (75/25 split)
5. **Kaplan-Meier Analysis**: Unadjusted survival curves
6. **Propensity Score Modeling**: Elastic net logistic regression with overlap weighting
7. **Causal Survival Forests**: Heterogeneous treatment effect estimation with E-values
8. **CAST Curve Analysis**: Time-varying treatment effects with covariance regularization
9. **Subgroup Analyses**: Age, sex, grade, and IDH mutation status subgroups
10. **Validation Tests**: 
    - Placebo (treatment permutation) tests
    - Unobserved confounder sensitivity tests
    - Negative control tests

## Methodological Features

### Dataset Filtering
- Exclusion of specific cohorts based on data quality and clinical considerations
- Handling of study-specific biases and missing data patterns

### IDH Stratification
- Separate analyses for IDH-mutant and IDH-wildtype subgroups
- Captures molecular subtype heterogeneity in treatment effects

### Comprehensive Covariate Set
- **Demographics**: Age, Sex, Location
- **Clinical**: WHO Grade, Histology, Extent of Resection
- **Molecular**: IDH mutation status, 1p/19q codeletion
- **Treatment Interactions**: Alternative treatment modality

### CAST Framework
- Bootstrap estimation of between-horizon covariances
- Ledoit-Wolf shrinkage for covariance regularization
- Parametric (quadratic) and nonparametric (smoothing spline) models
- Bootstrap confidence bands

## Project Structure

```
Updated_glioma_analysis/
├── install_packages.R              # Package installation
├── run_all_scenarios.R             # Run all 6 scenarios
├── run_cgga_scenarios.R            # Run CGGA scenarios only
├── create_table1.R                 # Generate Table 1: Patient Characteristics
├── create_table2.R                 # Generate Table 2: ATE Estimates
├── create_zoomed_cast_curves.R     # Generate CAST curve figures
├── dag_evaluation.R                # DAG construction and evaluation
├── README.md                       # This file
├── TCGA_analysis/                  # TCGA cohort analyses
│   ├── TCGA_Radiotherapy_OS/
│   ├── TCGA_Radiotherapy_PFS/
│   ├── TCGA_Chemotherapy_OS/
│   └── TCGA_Chemotherapy_PFS/
└── CGGA_analysis/                  # CGGA cohort analyses
    ├── CGGA_Radiotherapy_OS/
    └── CGGA_Chemotherapy_OS/
```

Each scenario directory contains:
- `run_analysis.R`: Main analysis script
- `analyze_missing_values.R`: Data cleaning script
- `seperated_scripts/`: Modular analysis components
- `cleaned_data_output/`: Results directory
- `Missing Data/`: Missingness reports

## Output Files

### Causal Forest Results
- `train_and_test_ATE_SP.csv`: Average treatment effects on survival probability (with E-values)
- `train_and_test_ATE_RMST.csv`: Average treatment effects on restricted mean survival time (with E-values)

### CAST Curves
- `cast_*.png`: CAST curve visualizations for each scenario and metric
- `subgroup_*.png`: Subgroup-specific CAST curves

### Propensity Score Analysis
- `propensity_scores_histogram_train.png`: Propensity score distributions
- `cv_glmnet_model_coefs.csv`: Model coefficients

### Validation Tests
- `dummy_outcome_results/`: Placebo test results
- `fake_confounder_results/`: Unobserved confounder sensitivity tests
- `negative_control_results/`: Negative control test results

### Survival Analysis
- `Kaplan_Meier_Survival_Curves.png`: Unadjusted survival curves

### Subgroup Analyses
- `subgroup_cates/`: Subgroup-specific conditional average treatment effects
- `subgroup_cast_curves/`: Subgroup CAST curves

## Component Scripts

Each scenario's `seperated_scripts/` directory contains:

- `libraries.R`: Package loading and installation
- `utility_functions.R`: Shared utility functions
- `data_preparation.R`: Data preprocessing functions
- `survival_analysis.R`: Survival analysis and visualization
- `propensity_score.R`: Propensity score estimation
- `causal_forests.R`: Causal survival forest implementation
- `time_varying_effects.R`: CAST curve methodology
- `validation_tests.R`: Refutation and validation tests
- `subgroup_cates.R`: Subgroup analysis functions
- `subgroup_cast_curves.R`: Subgroup CAST curve generation

## Required R Packages

- **Data Manipulation**: `tidyverse`, `dplyr`
- **Missing Value Handling**: `mice`, `missForest`
- **Machine Learning**: `glmnet`, `grf`
- **Survival Analysis**: `survival`, `survminer`
- **Visualization**: `ggplot2`
- **Causal Inference**: `dagitty`, `ggdag`

## Data Availability

- **TCGA Data**: Available through the [Genomic Data Commons (GDC) Data Portal](https://portal.gdc.cancer.gov/)
- **CGGA Data**: Available through the [Chinese Glioma Genome Atlas website](http://www.cgga.org.cn/)

## Citation

If you use this code in your research, please cite:

[Citation will be added upon publication]

## License

[Specify license - e.g., MIT, GPL-3.0]

## Contact

For questions or issues, please open an issue on GitHub or contact the repository maintainers.

## Acknowledgments

This analysis uses the CAST (Causal Analysis of Survival Trajectories) framework. The CAST framework code is available at: https://github.com/CAST-FW/HNSCC
