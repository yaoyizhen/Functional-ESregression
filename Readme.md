# README

## Overview

This repository accompanies **Functional Expected Shortfall Regression**.

1. **Simulation**: Codes and results for simulation experiments.
2. **RealData**: Codes and results for empirical applications.
3. **package_code**: Supplementary package functions adapted from hdanova (https://github.com/linulysses/hdanova) to address compatibility issues. This directory also includes `joint_linearity.R` for the joint quantile and ES linearity diagnostic.

Rendering requires Pandoc, the R packages `rmarkdown`, `knitr`, `ggplot2`, and `reshape2`, and Cairo PDF support in R. The estimators use `fdapace`, `quantreg`, `esreg`, and `conquer`. The slope tests also use `MASS`.

## 1. Simulation

- `estimation.R` implements the simulation estimators.
- `run_predictions.R` runs the prediction experiments, and `report_predictions.R` summarizes the results.
- `test.R` runs the hypothesis-testing simulation.
- `res/` contains the saved simulation results.
- `fig/` contains the simulation figures.

Run `vis.Rmd` to reproduce the simulation tables and figures from the supplied results.

## 2. RealData

### (a) Currency

- `EURUSD_2005_2020_combined.csv` is the input to the EUR/USD analysis. The 2005–2020 minute data are available from [FutureSharks/financial-data](https://github.com/FutureSharks/financial-data).
- Run `exchangerate.Rmd` to reproduce the EUR/USD analysis. Figures are saved in `fig/`.

### (b) PAdata

- `data/` contains NHANES inputs from the [CDC National Center for Health Statistics](https://www.cdc.gov/nchs/).
- Run `BMI.Rmd` to reproduce the BMI analysis. Figures are saved in `fig/`.
