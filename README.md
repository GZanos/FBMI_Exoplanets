# FBMI — Exoplanet Application

This repository contains code for applying the FBMI (Fuzzy Bayesian Multiple Imputation) approach to the exoplanet application.

## Instructions for Running the Code

To run the code for any application, follow the steps below:

1. **Download the repository:** Download the current folder structure from this GitHub repository, preserving the directory hierarchy.
2. **Perform data diagnostics:** Examine the new dataset to assess multicollinearity among predictors and determine the distribution of the target variable.
3. **Conduct feature selection:** Apply the feature selection approach to identify the relevant predictors and generate the training data.
4. **Configure the FBMI JAGS model:** Modify the distribution specification in the FBMI JAGS model definition according to whether the target variable exhibits a unimodal or bimodal distribution.
5. **Run FBMI:** Execute the FBMI script to obtain the imputation results.

> **Note:** Ensure that the input data, selected features, and JAGS model distribution specification are consistent before running the FBMI script.
