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

