# SPRESTO_Skin-AD

# Multi-Omic Skin Trajectory Prediction (S-PRESTO)

This repository contains the R scripts used to perform the multi-omic feature selection, predictive modeling (ROC-AUC), and network topology analysis for the manuscript investigating early-life skin molecular signatures and Atopic Dermatitis (AD) risk.

## 1. System Requirements

### Hardware requirements
This script requires only a standard computer with enough RAM to support typical in-memory operations. No non-standard hardware is required. 

### Software requirements
- **OS:** Windows 10/11, macOS (Catalina or newer), or Linux (Ubuntu 20.04+).
- **R Version:** Tested on R version 4.1.0 and above.
- **Dependencies:** 
  The following R packages are required:
  - `dplyr` (v1.0.0+)
  - `glmnet` (v4.1+)
  - `caret` (v6.0+)
  - `pROC` (v1.18+)
  - `igraph` (v1.3+)
  - `Hmisc` (v4.7+)

## 2. Installation Guide

1. Install [R](https://cran.r-project.org/) and [RStudio](https://posit.co/download/rstudio-desktop/).
2. Clone or download this repository.
3. Open RStudio and install the required dependencies by running the following command in the console:

```R
install.packages(c("dplyr", "glmnet", "caret", "pROC", "igraph", "Hmisc"))
```

*Typical install time:* 2 to 5 minutes on a normal desktop computer, depending on internet speed.

## 3. Demo

We have provided a streamlined version of the code (`main_analysis.R`) that includes a built-in simulated dataset to demonstrate the functionality of the algorithms without requiring access to protected patient health information.

### Instructions to run the demo:
1. Open the `main_analysis.R` script in RStudio.
2. Highlight all the code and click **Run** (or source the script).
3. The script will automatically generate a dummy matrix of 60 samples (simulating Bacteria, AMPs, and NMFs), run the elastic net stability selection, compute the nested cross-validated ROC-AUC, and build a Spearman correlation network.

### Expected Output:
The console will print out:
- The top 5 features ranked by stability score.
- The cross-validated Model AUC with 95% Confidence Intervals.
- The number of nodes and edges generated in the topological network.

*Expected run time for demo:* < 30 seconds on a normal desktop computer.

## 4. Instructions for Use on Custom Data

To run these algorithms on your own multi-omic datasets:
1. Format your data as a `.csv` file where rows are samples and columns are features (Microbes, Proteins, Metabolites) and metadata (TimePoint, Outcome).
2. Ensure your binary outcome variable is formatted as a factor (e.g., `factor(Outcome, levels = c("Healthy", "AD"))`).
3. Replace the `demo_data` generation block in `main_analysis.R` with a `read.csv()` command pointing to your data.
4. Update the `bacteria_vars`, `amp_vars`, and `nmf_vars` lists in the script to match your specific column names.
5. Note: For actual high-dimensional analysis, increase the `n_bootstrap` parameter in the `stability_elastic_net` function from `20` (used for the fast demo) to `100` (as used in the manuscript).

## License
This code is covered under the **MIT License**.
