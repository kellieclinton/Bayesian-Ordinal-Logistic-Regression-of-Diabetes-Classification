# Bayesian-Ordinal-Logistic-Regression-of-Diabetes-Classification

A Bayesian statistical modeling project in R (`brms`) investigating how demographic, metabolic, and renal biomarkers are associated with the cumulative odds of being classified as **Non-Diabetic (N)**, **Prediabetic (P)**, or **Diabetic (Y)** among patients at the Medical City Hospital in Iraq.

## Overview

Diabetes mellitus is a chronic metabolic disorder characterized by persistent hyperglycemia. Rather than treating diagnosis as a binary outcome, this study models the natural clinical progression across three ordered stages (`N < P < Y`) using **cumulative ordinal logistic regression**. Bayesian inference was chosen to obtain full posterior distributions, regularize estimates via weakly informative priors, and directly quantify uncertainty around clinical associations.

## Dataset & Preprocessing

* **Source:** Clinical laboratory dataset from patients at Medical City Hospital in Iraq (obtained via Kaggle; $N = 999$ complete cases).
* **Outcome Definition & Data Cleaning:**
  * Because `HbA1c` clinically defines diabetes status, it was excluded as a predictor to prevent target leakage and instead used to verify outcome labels based on American Diabetes Association (ADA) thresholds:
    * **Non-Diabetic (`N`):** $\text{HbA1c} < 5.7\%$ ($n = 148$, $14.81\%$)
    * **Prediabetic (`P`):** $5.7\% \leq \text{HbA1c} < 6.5\%$ ($n = 90$, $9.01\%$)
    * **Diabetic (`Y`):** $\text{HbA1c} \geq 6.5\%$ ($n = 761$, $76.18\%$)
  * Reconciled **83 inconsistent classifications** using standard HbA1c cutoffs and removed 1 zero-cholesterol outlier/missing record.
* **Feature Engineering:**
  * **Log-transformed** right-skewed biomarkers (`Urea`, `Creatinine`, `Triglycerides`, `HDL`, `VLDL`).
  * **Standardized ($z$-scored)** all continuous predictors so regression coefficients and odds ratios reflect a 1-SD change on comparable scales.

## Model Specification & Priors

Two cumulative logit models were fitted using MCMC (`4 chains`, `4,000 iterations` per chain, `2,000 warmup`, yielding `8,000` post-warmup draws):

1. **Model 1 (Demographics Only):**
   $$\text{Class} \sim \text{z\_Age} + \text{GenderM} + \text{z\_BMI}$$
2. **Model 2 (Demographics + Metabolic & Renal Biomarkers):**
   $$\text{Class} \sim \text{z\_Age} + \text{GenderM} + \text{z\_BMI} + \text{z\_Chol} + \text{z\_log\_Urea} + \text{z\_log\_Cr} + \text{z\_log\_TG} + \text{z\_log\_HDL} + \text{z\_LDL} + \text{z\_log\_VLDL}$$

* **Priors:** Weakly informative $\mathcal{N}(0, 1)$ priors on standardized regression coefficients and $\text{Student-}t(3, 0, 2.5)$ priors on the two ordered cutpoints ($\tau_1 < \tau_2$).
* **Sensitivity Analysis:** Both models were refitted with wider $\mathcal{N}(0, 2)$ coefficient priors to verify robustness.

## Key Findings

### Posterior Estimates (Model 2)

| Predictor | Category | Posterior Mean | SD | 95% Credible Interval | Posterior Evidence ($P(\beta > 0) > 0.95$) |
| :--- | :--- | :---: | :---: | :---: | :---: |
| **BMI (`z_BMI`)** | Demographic | **1.34** | 0.13 | `[1.09, 1.60]` | Strong positive association |
| **Age (`z_Age`)** | Demographic | **0.64** | 0.10 | `[0.45, 0.83]` | Strong positive association |
| **Cholesterol (`z_Chol`)** | Metabolic | **0.39** | 0.12 | `[0.15, 0.63]` | Strong positive association |
| **VLDL (`z_log_VLDL`)** | Metabolic | **0.34** | 0.13 | `[0.08, 0.61]` | Strong positive association |
| **Triglycerides (`z_log_TG`)** | Metabolic | **0.25** | 0.12 | `[0.02, 0.48]` | Strong positive association |
| **Gender (`GenderM`)** | Demographic | 0.19 | 0.19 | `[-0.18, 0.57]` | Uncertain (includes 0) |
| **Urea (`z_log_Urea`)** | Renal | 0.11 | 0.12 | `[-0.13, 0.35]` | Uncertain (includes 0) |
| **Creatinine (`z_log_Cr`)** | Renal | -0.06 | 0.13 | `[-0.31, 0.19]` | Uncertain (includes 0) |
| **LDL (`z_LDL`)** | Metabolic | -0.07 | 0.12 | `[-0.29, 0.17]` | Uncertain (includes 0) |
| **HDL (`z_log_HDL`)** | Metabolic | -0.08 | 0.10 | `[-0.28, 0.12]` | Uncertain (includes 0) |

### Diagnostics & Model Comparison

* **MCMC Convergence:** Both models achieved excellent mixing and convergence ($\hat{R} \leq 1.0016$, $\text{Bulk ESS} > 5,700$, $\text{Tail ESS} > 5,100$), confirmed by trace plots and posterior predictive checks.
* **LOO-CV Comparison:** Approximate leave-one-out cross-validation strongly favored **Model 2** ($\text{LOOIC} = 1007.70$) over **Model 1** ($\text{LOOIC} = 1044.94$), improving expected log predictive density ($\Delta\text{ELPD} = 18.6$, $\text{SE} = 6.1$) with all Pareto-$k < 0.7$.
* **Prior Sensitivity:** Refitting under wider $\mathcal{N}(0, 2)$ priors produced virtually identical posterior means and 95% credible intervals, confirming that the five key predictors (`BMI`, `Age`, `Cholesterol`, `VLDL`, and `Triglycerides`) are robust to prior choice.

## Tech Stack & Dependencies

* **Language:** R
* **Packages:** `brms`, `loo`, `bayesplot`, `tidyverse`

## How to Run

1. Clone this repository:
   ```bash
   git clone https://github.com<your-username>/<your-repo-name>.git
   cd <your-repo-name>
   ```
2. Install required R packages:
   ```r
   install.packages(c("brms", "loo", "bayesplot", "tidyverse"))
   ```
3. Run the R script or RMarkdown file to reproduce data cleaning, MCMC sampling, LOO-CV comparison, and posterior predictive checks.

## Limitations & Future Work

* **Single-Center & Class Imbalance:** Data come from a single hospital with a high proportion of diabetic patients ($76.18\%$), which may limit generalizability to broader screening populations.
* **Future Extensions:** Incorporating non-linear spline terms for age/BMI or hierarchical modeling across multi-center clinical datasets could further improve calibration for the prediabetic group.
