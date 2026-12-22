# Multivariate Analysis of the German Credit Data (PCA, MDS & DB-GLMs)

This repository contains the code, figures, and reports for a two-part multivariate analysis of the **Statlog (German Credit Data)** dataset ($n = 1000$ loan applicants, mixed-type variables), developed for the *Multivariate Analysis* course in the **Master in Statistics for Data Science** at **Universidad Carlos III de Madrid (UC3M)**.

- **Authors:** Carmen Estévez Martínez & Carlos Porter Almaraz
- **Date:** November – December 2026
- **Dataset:** [Statlog (German Credit Data) – UCI Machine Learning Repository](https://archive.ics.uci.edu/dataset/144)

---

## Repository Structure

```text
.
├── part1_pca/
│   ├── figures_part1/                  # Generated plots for Part 1 (EDA & PCA)
│   ├── part1_PCA_code.R                # R script: preprocessing, EDA, PCA & stability
│   ├── part1_PCA_report.pdf            # Full report for Assignment 1 (Nov 2026)
│   └── results.rds                     # Saved intermediate R objects from Part 1
│
├── part2_MDS_DB-models/
│   ├── figures/                        # Generated plots for Part 2 (MDS & DB-GLMs)
│   ├── functions_MDS_DB.R              # Custom helper functions (Gower, RelMS, jackknife, etc.)
│   ├── german.data                     # Raw Statlog German Credit dataset
│   ├── part2_MDS_DB-models_code.R      # R script: MDS, RelMS, robustness & DB-GLM modeling
│   └── part2_MDS_DB-models_report.pdf  # Full report for Assignment 2 (Dec 2026)
│
├── .gitignore
└── README.md
```

---

## Dataset & Preprocessing

The original dataset contains $n = 1000$ observations (700 **Good** payers, 300 **Bad** payers) and 21 attributes with no missing values or duplicated rows. Six redundant or near-constant columns were discarded (`A18`, `A10`, `A14` due to dominant categories > 81%; `A12`, `A6`, `A17` due to overlap with kept variables), leaving **14 explanatory variables + 1 binary target**:

- **Quantitative (6):** `Duration` (months), `CreditAmount` (DM), `InstallmentRate` (1–4), `ResidenceSince` (1–4), `Age` (years), `ExistingCredits` (1–4).
- **Binary (2):** `Telephone`, `ForeignWorker`.
- **Multiclass (6):** `CheckingAccount`, `CreditHistory`, `Purpose`, `Employment`, `PersonalStatus`, `Housing`.
- **Target (1):** Credit risk (`Good` = 700, `Bad` = 300).

**Key preprocessing steps:**
- Recoded factor labels into human-readable categories.
- Applied $\log$ transformations to the three strongly right-skewed continuous variables: `Duration` (skewness $1.09 \to -0.13$), `CreditAmount` ($1.95 \to 0.13$), and `Age` ($1.02 \to 0.42$).
- Left the three discrete 1–4 scores untransformed.

---

## Project Summary & Key Results

### Part 1: Descriptive Analysis & Principal Component Analysis (PCA)
* **Why correlation matrix $R$?** Raw `CreditAmount` accounts for **99.997%** of the total variance ($\text{tr}(S) = 7{,}960{,}153$), making covariance-based PCA meaningless. All PCA analyses are therefore performed on the correlation matrix $R$ of the log-transformed, standardised quantitative block.
* **Low redundancy:** Only `log(Duration)` and `log(CreditAmount)` show a strong correlation ($r = 0.62$). Consequently, **4 principal components** are retained to reach the 80% threshold (**83.6%** cumulative variance; Kaiser suggests 3, Jolliffe suggests 5):
  - **PC1 (27.5%):** Credit size (`log(CreditAmount)` $r = 0.93$, `log(Duration)` $r = 0.85$).
  - **PC2 (22.7%):** Stability / life stage (`log(Age)` $r = 0.74$, `ResidenceSince` $r = 0.68$, `ExistingCredits` $r = 0.51$).
  - **PC3 (18.2%):** Financial burden (`InstallmentRate` $r = 0.89$).
  - **PC4 (15.3%):** Existing credits vs. residence time (`ExistingCredits` $r = 0.80$, `ResidenceSince` $r = -0.48$).
* **Group structure & stability:** Bad payers shift slightly toward higher PC1 and PC3 scores, though the classes overlap heavily. Leave-one-out jackknife stability confirms the representation is very stable (median 90% stability radius: **0.024**).

### Part 2: Multidimensional Scaling (MDS) & Distance-Based GLMs
Using all 14 mixed-type explanatory variables simultaneously:

* **Gower's Distance & Euclidean Property:** The Gower similarity matrix yields a positive semi-definite Gram matrix with **999 positive eigenvalues** (no negative eigenvalues below $-10^{-8}$), confirming a Euclidean representation. Variability is spread smoothly across dimensions: **18.3%** in 2 axes, **20 axes** for 80%, and **29 axes** for 90%.
* **Gower vs. Related Metric Scaling (RelMS):**
  - *Gower* is dominated by categorical/housing variables (`ResidenceSince`, `Housing`, `CreditHistory`, `PersonalStatus`), giving little weight to `Duration` and `CreditAmount`.
  - *RelMS* (combining Mahalanobis distance on quantitative variables and Hamming distance on categorical variables) reverses this pattern: quantitative variables dominate (`InstallmentRate` $r = 0.76$, `Duration` $r = 0.82$), and only **14 axes** are needed to reach 80% variability.
* **Stability & Robustness (5% outlier contamination):**
  - On clean data, Gower is almost twice as stable under jackknife (mean 95% radius **0.015** vs. **0.028** for RelMS).
  - Under 5% contamination (scenarios C1 and C2), **Gower** barely moves (Procrustes $\ge 0.996$) but *hides* outliers (isolation index $\approx 0.91\text{–}0.92$); **classical RelMS** gets distorted and masks outliers; **robust RelMS** (5% trimmed covariance) preserves the structure (Procrustes $0.975\text{–}0.984$) and clearly isolates outliers (isolation index **2.80–3.26**).
* **Distance-Based Predictive Models (DB-GLM, logit link):**
  Evaluated on a stratified **750 / 250** train–test split. Effective ranks were chosen by minimising GCV ($k = 19$ for Gower, $k = 15$ for RelMS) and compared against a classical logistic GLM (34 parameters).

| Model | Rule | Cut-off | Accuracy | Sensitivity | Specificity | AUC | Gini | Mean Cost ($FN=5, FP=1$) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **DB-GLM Gower** ($k=19$) | Default | 0.500 | 0.760 | 0.480 | 0.880 | 0.792 | 0.583 | 0.864 |
| **DB-GLM Gower** ($k=19$) | K-S | 0.308 | 0.724 | 0.760 | 0.709 | 0.792 | 0.583 | 0.564 |
| **DB-GLM Gower** ($k=19$) | Min. cost | 0.140 | 0.576 | 0.920 | 0.429 | 0.792 | 0.583 | 0.520 |
| **DB-GLM RelMS** ($k=15$) | Default | 0.500 | 0.764 | 0.507 | 0.874 | 0.794 | 0.589 | 0.828 |
| **DB-GLM RelMS** ($k=15$) | K-S | 0.309 | 0.724 | 0.720 | 0.726 | 0.794 | 0.589 | 0.612 |
| **DB-GLM RelMS** ($k=15$) | Min. cost | 0.140 | 0.548 | 0.907 | 0.394 | 0.794 | 0.589 | 0.564 |
| **Classical GLM** (34 params) | Default | 0.500 | 0.744 | 0.480 | 0.857 | 0.810 | 0.619 | 0.880 |
| **Classical GLM** (34 params) | K-S | 0.237 | 0.680 | 0.840 | 0.611 | 0.810 | 0.619 | 0.512 |
| **Classical GLM** (34 params) | Min. cost | 0.130 | 0.572 | 0.960 | 0.406 | 0.810 | 0.619 | 0.476 |

*Main takeaway:* DB-GLMs achieve predictive performance comparable to classical logistic regression with fewer dimensions (15–19 vs. 34 parameters). Choosing an appropriate classification cut-off (K-S or minimum-cost) matters far more than the choice of model, reducing mean misclassification cost by **26%–46%** compared to the default 0.50 threshold.

---

## Requirements & How to Run

### Prerequisites
Make sure you have **R** ($\ge 4.0$) installed along with the following packages:

```r
install.packages(c("ggplot2", "patchwork", "dbstats"))
```
*(Depending on the plotting utilities used in Part 1, you may also need standard packages such as `GGally`, `dplyr`, `tidyr`, or `gridExtra` if prompted.)*

### Running Part 1 (EDA & PCA)
Set your working directory to `part1_pca/` and run the script:

```r
setwd("part1_pca")
source("part1_PCA_code.R")
```
Or from the terminal:
```bash
cd part1_pca && Rscript part1_PCA_code.R
```

### Running Part 2 (MDS, RelMS & DB-GLMs)
Set your working directory to `part2_MDS_DB-models/` and run the script. It automatically loads `functions_MDS_DB.R` and `german.data` using relative paths, and saves fitted DB-GLM objects locally via a `load_or_fit` pattern (so subsequent runs skip refitting if `.rds` cache files exist):

```r
setwd("part2_MDS_DB-models")
source("part2_MDS_DB-models_code.R")
```
Or from the terminal:
```bash
cd part2_MDS_DB-models && Rscript part2_MDS_DB-models_code.R
```

---

## References
1. Hofmann, H. *Statlog (German Credit Data)*. UCI Machine Learning Repository.
2. Cuadras, C. M., & Arenas, C. (1990). A distance-based model for prediction with mixed data. *Communications in Statistics: Theory and Methods*, 19, 2261–2279.
3. Gower, J. C., & Hand, D. J. (1996). *Biplots*. Chapman and Hall.
4. De Leeuw, J., & Meulman, J. (1986). A special jackknife for multidimensional scaling. *Journal of Classification*, 3, 97–112.
5. Grané, A., Salini, S., & Verdolini, E. (2021). Robust multivariate analysis for mixed-type data. *Socio-Economic Planning Sciences*, 73, 100907.
6. Costa, T., Boj, E., & Fortiana, J. (2012). Bondad de ajuste y elección del punto de corte en regresión logística basada en distancias. *Anales del Instituto de Actuarios Españoles*, 18, 19–40.

