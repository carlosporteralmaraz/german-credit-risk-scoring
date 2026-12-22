# Multivariate Analysis of the German Credit Data (PCA, MDS & DB-GLMs)

![R](https://img.shields.io/badge/Language-R%20(%E2%89%A5%204.0)-276DC3?logo=r&logoColor=white)
![Course](https://img.shields.io/badge/Course-Multivariate%20Analysis-success)
![University](https://img.shields.io/badge/UC3M-MSc%20Statistics%20for%20Data%20Science-002147)
![Dataset](https://img.shields.io/badge/Dataset-UCI%20German%20Credit%20(n%3D1000)-orange)

A comprehensive, two-part multivariate statistical analysis of the **Statlog (German Credit Data)** dataset ($n = 1000$ loan applicants, mixed-type variables), developed for the *Multivariate Analysis* course in the **Master in Statistics for Data Science** at **Universidad Carlos III de Madrid (UC3M)**.

- **Authors:** Carmen Estévez Martínez & Carlos Porter Almaraz
- **Date:** November – December 2026
- **Reports:** [`part1_PCA_report.pdf`](part1_pca/part1_PCA_report.pdf) · [`part2_MDS_DB-models_report.pdf`](part2_MDS_DB-models/part2_MDS_DB-models_report.pdf)
- **Dataset:** [Statlog (German Credit Data) – UCI Machine Learning Repository](https://archive.ics.uci.edu/dataset/144)

---

## Table of Contents
1. [Repository Structure](#repository-structure)
2. [Dataset & Preprocessing](#dataset--preprocessing)
3. [Part 1: Descriptive Analysis & Principal Component Analysis (PCA)](#part-1-descriptive-analysis--principal-component-analysis-pca)
4. [Part 2: Multidimensional Scaling (MDS) & Distance-Based GLMs](#part-2-multidimensional-scaling-mds--distance-based-glms)
5. [Key Conclusions](#key-conclusions)
6. [Requirements & How to Run](#requirements--how-to-run)
7. [References](#references)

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

The original dataset contains **$n = 1000$ loan applicants** (700 **Good** payers, 300 **Bad** payers) and 21 attributes with **zero missing values** and **zero duplicated rows**. Six columns were discarded (`A18`, `A10`, `A14` due to dominant categories $> 81\%$; `A12`, `A6`, `A17` due to conceptual overlap with retained variables), leaving **14 explanatory variables + 1 binary target**:

| Type | Count | Variables |
| :--- | :---: | :--- |
| **Quantitative** | 6 | `Duration` (months), `CreditAmount` (DM), `InstallmentRate` (1–4), `ResidenceSince` (1–4), `Age` (years), `ExistingCredits` (1–4) |
| **Binary** | 2 | `Telephone`, `ForeignWorker` |
| **Multiclass** | 6 | `CheckingAccount` (4), `CreditHistory` (5), `Purpose` (10), `Employment` (5), `PersonalStatus` (4), `Housing` (3) |
| **Target** | 1 | Credit risk (`Good` = 700, `Bad` = 300) |

### Transformations & Quality Control
- Recoded original factor codes (`A11`, `A12`, …) into human-readable labelled factors.
- Applied **logarithmic transformations** to the three strongly right-skewed continuous variables, dramatically reducing skewness and boxplot outliers (1.5 × IQR rule):
  - `Duration`: skewness $1.09 \to -0.13$ (outliers $70 \to 7$)
  - `CreditAmount`: skewness $1.95 \to 0.13$ (outliers $72 \to 1$)
  - `Age`: skewness $1.02 \to 0.42$ (outliers $23 \to 0$)
- Left the three discrete 1–4 ordinal/count scores (`InstallmentRate`, `ResidenceSince`, `ExistingCredits`) untransformed.

<p align="center">
  <img src="part1_pca/figures_part1/fig_hist.png" width="48%" alt="Histograms before and after log transformation" />
  <img src="part1_pca/figures_part1/fig_box.png" width="48%" alt="Boxplots of standardized quantitative variables" />
</p>
<p align="center"><em>Left: Skewed continuous variables before and after log-transformation. Right: Boxplots of the six standardised quantitative variables.</em></p>

<p align="center">
  <img src="part1_pca/figures_part1/fig_cat.png" width="75%" alt="Distribution of categorical variables split by credit risk" />
</p>
<p align="center"><em>Distribution of the eight explanatory categorical variables, split by credit risk (Good vs. Bad).</em></p>

---

## Part 1: Descriptive Analysis & Principal Component Analysis (PCA)

### 1.1 Correlation Structure & Choice of Matrix
In the raw data, `CreditAmount` accounts for **99.997%** of the total sample variance ($\text{tr}(S) = 7{,}960{,}153$; generalised variance $|S| = 3.396 \times 10^{10}$), making a covariance-based PCA meaningless. All PCA analyses are therefore computed on the **correlation matrix $R$** of the log-transformed, standardised quantitative variables.

<p align="center">
  <img src="part1_pca/figures_part1/fig_cor.png" width="46%" alt="Correlation matrix heatmap" />
  <img src="part1_pca/figures_part1/fig_pairs.jpg" width="49%" alt="Scatterplot matrix conditioned on credit risk" />
</p>
<p align="center"><em>Correlation matrix heatmap (left) and scatterplot matrix conditioned on credit risk (right).</em></p>

The overall intercorrelation is low-to-moderate ($\det(R) = 0.40$, average $\text{VIF} = 1.48$). The only strong relationship is between `log(Duration)` and `log(CreditAmount)` ($r = 0.62$), followed by `log(CreditAmount)`–`InstallmentRate` ($r = -0.30$) and `ResidenceSince`–`log(Age)` ($r = 0.25$).

### 1.2 Number of Components & Interpretation
Following the 80% rule, **4 principal components** are retained (**83.6%** cumulative variance), acting as a compromise between Kaiser's criterion (3 PCs, 68.3%) and Jolliffe's criterion (5 PCs, 96.0%).

| PC | Eigenvalue | % Variability | Cumulative % | Kaiser (> 1) | Jolliffe (> 0.7) | Interpretation |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **PC1** | 1.649 | 27.5% | 27.5% | Retain | Retain | **Credit size:** `log(CreditAmount)` ($r=0.93$), `log(Duration)` ($r=0.85$) |
| **PC2** | 1.362 | 22.7% | 50.2% | Retain | Retain | **Life stage / stability:** `log(Age)` ($r=0.74$), `ResidenceSince` ($r=0.68$), `ExistingCredits` ($r=0.51$) |
| **PC3** | 1.090 | 18.2% | 68.3% | Retain | Retain | **Financial burden:** `InstallmentRate` ($r=0.89$), `log(Duration)` ($r=0.43$) |
| **PC4** | 0.917 | 15.3% | 83.6% | Discard | Retain | **Credits vs. residence:** `ExistingCredits` ($r=0.80$), `ResidenceSince` ($r=-0.48$) |
| **PC5** | 0.742 | 12.4% | 96.0% | Discard | Retain | — |
| **PC6** | 0.240 | 4.0% | 100.0% | Discard | Discard | — |

<p align="center">
  <img src="part1_pca/figures_part1/fig_scree.png" width="49%" alt="Scree plot and cumulative variance" />
  <img src="part1_pca/figures_part1/fig_load.png" width="47%" alt="PCA loadings / cross-correlations" />
</p>
<p align="center"><em>Left: Scree plot (Kaiser & Jolliffe thresholds) and cumulative explained variance. Right: Cross-correlations between PC1–PC4 and the quantitative variables.</em></p>

### 1.3 Individuals Representation & Leave-One-Out Stability
Bad applicants shift slightly toward higher **PC1** ($0.32$ vs. $-0.14$) and **PC3** ($0.25$ vs. $-0.11$) scores—i.e., larger/longer credits and higher instalment rates—but the two risk groups overlap heavily. Computing PCA separately within **Good** ($n=700$) and **Bad** ($n=300$) yields very similar eigenvalues and cumulative variance (84.5% vs. 82.1% for 4 PCs).

<p align="center">
  <img src="part1_pca/figures_part1/fig_scores.jpg" width="47%" alt="PCA individuals representation (PC1-PC2)" />
  <img src="part1_pca/figures_part1/fig_stab.jpg" width="49%" alt="PCA leave-one-out stability regions" />
</p>
<p align="center"><em>Left: PC1–PC2 biplot with 90% concentration ellipses. Right: 90% jackknife stability regions for the ten least stable units (radii × 10) and distribution of stability radii (median = 0.024, max = 0.063).</em></p>

---

## Part 2: Multidimensional Scaling (MDS) & Distance-Based GLMs

Unlike PCA, **MDS** and **DB-models** operate directly on distance matrices and therefore incorporate all **14 mixed-type explanatory variables** simultaneously (without using the target to build any distance).

### 2.1 Gower's Distance vs. Related Metric Scaling (RelMS)
- **Euclidean property:** Gower's similarity coefficient yields a positive semi-definite Gram matrix with **999 positive eigenvalues** (no negative eigenvalues below $-10^{-8}$), confirming an exact Euclidean representation.
- **Dimensionality:** Variability is spread across many axes:
  - *Gower:* **18.3%** in 2 axes, **20 axes** to reach 80%, **29 axes** to reach 90%.
  - *RelMS* (combining squared Mahalanobis distance on the 6 quantitative variables and Hamming distance on the 8 categorical variables, standardised to equal geometric variability): **17.7%** in 2 axes, **14 axes** to reach 80%.
- **Axis interpretation (reversed weights):**
  - *Gower* gives equal weight to all 14 variables, so categorical/housing variables dominate: **PCo1** (`Age` $r=0.52$, `ExistingCredits` $r=0.50$, `PersonalStatus` $V=0.37$), **PCo2** (`ResidenceSince` $r=-0.63$, `Housing` $V=0.54$), **PCo3** (`ExistingCredits` $r=-0.43$, `PersonalStatus` $V=0.36$, `CreditHistory` $V=0.33$). `Duration` and `CreditAmount` show weak influence ($|r|\le 0.22$).
  - *RelMS* reverses this: quantitative variables dominate (**PCo2**: `InstallmentRate` $r=0.76$; **PCo3**: `Duration` $r=0.82$; **PCo1**: `Age` $r=0.49$, `InstallmentRate` $r=0.44$). The correlation between squared distances of Gower and RelMS is $0.74$.

### 2.2 Stability (Jackknife) & Robustness (5% Outlier Contamination)
- **Stability on clean data** (250-applicant subsample, 2D map, 95% confidence hypersphere radii): Gower is almost twice as stable as classical RelMS (**mean radius 0.0153** vs. **0.0279**; max 0.0272 vs. 0.0568).
- **Robustness experiment:** Adding **5% synthetic outliers** (50 applicants) under two scenarios—**C1** (extreme quantitative values: $+4$ SD in `log(Duration)` and `log(CreditAmount)`) and **C2** (incoherent profile: very young applicant with very large credit, long employment, high checking balance)—reveals sharply different behaviors:

| Scenario | Metric | Procrustes Correlation | Isolation Index (> 1 = isolated) | Behavior |
| :---: | :--- | :---: | :---: | :--- |
| **C1** | Gower | 0.996 | 0.92 | Stable, but **blind** to outliers |
| **C1** | Classical RelMS | 0.993 | 1.25 | Mildly affected, weak isolation |
| **C1** | **Robust RelMS** (5% trim) | **0.984** | **3.26** | **Preserves structure & isolates outliers** |
| **C2** | Gower | 0.998 | 0.91 | Stable, but **blind** to outliers |
| **C2** | Classical RelMS | 0.923 | 0.97 | Distorted and masks outliers |
| **C2** | **Robust RelMS** (5% trim) | **0.975** | **2.80** | **Preserves structure & isolates outliers** |

---

### 2.3 Distance-Based Predictive Models (DB-GLM, Logit Link)
We model $P(\text{Bad})$ on a stratified **750 training / 250 test** split using `dbstats::dbglm` with both Gower and RelMS distances, selecting the effective rank $k$ by minimising **GCV**, and comparing against a classical logistic regression (**34 parameters**).

#### Effective Rank Selection (Training Set)
- **DB-GLM Gower:** GCV selects **$k = 19$** (Deviance = 735.5, AIC = 775.5, GCV = 1.0323); BIC prefers $k = 14$ (BIC = 855.6), with marginal improvement beyond 14 axes.
- **DB-GLM RelMS:** All three criteria (GCV, AIC, BIC) agree on **$k = 15$** (Deviance = 743.8, AIC = 775.8, BIC = 849.7, GCV = 1.0326).

#### Out-of-Sample Performance & Cut-off Optimization (Costa, Boj & Fortiana, 2012)
Because the dataset documentation assigns an asymmetric misclassification cost (**accepting a Bad payer costs 5× rejecting a Good payer**: $FN=5, FP=1$), the default $0.50$ threshold is suboptimal. We evaluate three cut-off rules chosen on the **training set** and applied to the **250 test applicants**:

| Model | Rule | Cut-off | Accuracy | Sensitivity (Bad) | Specificity (Good) | AUC | Gini | Mean Cost ($FN=5, FP=1$) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **DB-GLM Gower** ($k=19$) | Default | 0.500 | 0.760 | 0.480 | 0.880 | 0.792 | 0.583 | 0.864 |
| **DB-GLM Gower** ($k=19$) | K-S ($s^*$) | 0.308 | 0.724 | 0.760 | 0.709 | 0.792 | 0.583 | 0.564 (−35%) |
| **DB-GLM Gower** ($k=19$) | Min. cost | 0.140 | 0.576 | 0.920 | 0.429 | 0.792 | 0.583 | 0.520 (−40%) |
| **DB-GLM RelMS** ($k=15$) | Default | 0.500 | 0.764 | 0.507 | 0.874 | 0.794 | 0.589 | 0.828 |
| **DB-GLM RelMS** ($k=15$) | K-S ($s^*$) | 0.309 | 0.724 | 0.720 | 0.726 | 0.794 | 0.589 | 0.612 (−26%) |
| **DB-GLM RelMS** ($k=15$) | Min. cost | 0.140 | 0.548 | 0.907 | 0.394 | 0.794 | 0.589 | 0.564 (−32%) |
| **Classical GLM** (34 params) | Default | 0.500 | 0.744 | 0.480 | 0.857 | 0.810 | 0.619 | 0.880 |
| **Classical GLM** (34 params) | K-S ($s^*$) | 0.237 | 0.680 | 0.840 | 0.611 | 0.810 | 0.619 | 0.512 (−42%) |
| **Classical GLM** (34 params) | Min. cost | 0.130 | 0.572 | 0.960 | 0.406 | 0.810 | 0.619 | 0.476 (−46%) |

<p align="center">
  <img src="part2_MDS_DB-models/figures/corte_ks_roc.png" width="90%" alt="Training ROC curves and K-S cut-offs" />
</p>
<p align="center"><em>Training-set ROC curves with the Kolmogorov–Smirnov optimal cut-off ($s^*$) for each model.</em></p>

<p align="center">
  <img src="part2_MDS_DB-models/figures/corte_misclass.png" width="49%" alt="Misclassification probabilities on the test sample" />
  <img src="part2_MDS_DB-models/figures/corte_coste.png" width="47%" alt="Mean misclassification cost curve on the test sample" />
</p>
<p align="center"><em>Left: Test-set misclassification probabilities (overall, Good rejected, Bad accepted) as functions of the cut-off. Right: Mean cost per applicant ($FN=5, FP=1$) on the test set; the dotted line marks the theoretical Bayes optimum $p^* = 1/6 \approx 0.167$.</em></p>

#### Model Diagnostics
<p align="center">
  <img src="part2_MDS_DB-models/figures/dbglm_diag_gower.png" width="48%" alt="DB-GLM Gower diagnostics" />
  <img src="part2_MDS_DB-models/figures/dbglm_diag_relms.png" width="48%" alt="DB-GLM RelMS diagnostics" />
</p>
<p align="center"><em>Diagnostic plots for DB-GLM Gower ($k=19$, left) and DB-GLM RelMS ($k=15$, right). Leverages are small (max ~0.07–0.09) with no strongly influential observations.</em></p>

---

## Key Conclusions

1. **Weak redundancy across features:** Both PCA (quantitative block) and MDS (all 14 mixed variables) confirm that variables are weakly correlated, so 2D maps only offer partial views (**50.2%** in PCA; **18.3%** in Gower MDS).
2. **Distance choice matters:** Gower emphasises categorical/housing profiles and is stable on clean data, while RelMS gives proper weight to quantitative variables and achieves 80% variability in fewer axes (14 vs. 20). Under contamination, **only robust RelMS** both preserves structure and detects outliers.
3. **Descriptive ≠ Predictive:** Neither PCA nor MDS visually separates Good and Bad payers—their goal is geometric representation, not classification.
4. **DB-GLM matches classical GLM with fewer dimensions:** With $k=15\text{–}19$ principal coordinates, DB-GLMs match the out-of-sample predictive power of a 34-parameter logistic regression (Accuracy ~0.76 vs. 0.74; AUC ~0.79 vs. 0.81).
5. **Cut-off selection dominates model choice:** Moving from the default $0.50$ threshold to the K-S or minimum-cost cut-off reduces average misclassification cost by **26%–46%** across all three models.

---

## Requirements & How to Run

### Prerequisites
Install **R** ($\ge 4.0$) and the required packages:

```r
install.packages(c("ggplot2", "patchwork", "dbstats"))
```
*(Depending on the plotting utilities in Part 1, you may also be prompted for `GGally`, `dplyr`, `tidyr`, or `gridExtra`.)*

### Part 1: EDA & PCA
From R / RStudio:
```r
setwd("part1_pca")
source("part1_PCA_code.R")
```
Or from the terminal:
```bash
cd part1_pca && Rscript part1_PCA_code.R
```

### Part 2: MDS, RelMS & DB-GLMs
The script uses relative paths to load `functions_MDS_DB.R` and `german.data`, and caches fitted `dbglm` models locally via a `load_or_fit` pattern (skipping refits if local `.rds` files exist).

From R / RStudio:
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
5. Krzanowski, W. J. (2006). Sensitivity in metric scaling and analysis of distance. *Biometrics*, 62, 239–244.
6. Grané, A., Salini, S., & Verdolini, E. (2021). Robust multivariate analysis for mixed-type data: novel algorithm and its practical application in socio-economic research. *Socio-Economic Planning Sciences*, 73, 100907.
7. Costa, T., Boj, E., & Fortiana, J. (2012). Bondad de ajuste y elección del punto de corte en regresión logística basada en distancias. *Anales del Instituto de Actuarios Españoles*, 18, 19–40.
