# German Credit Risk: PCA, Multidimensional Scaling and Distance-Based Models

Multivariate analysis of 1,000 loan applicants in R, from exploratory PCA to distance-based logistic regression and cost-sensitive cut-off selection.

**Authors:** Carlos Porter Almaraz and Carmen Estévez Martínez
Master in Statistics for Data Science, Universidad Carlos III de Madrid

## Key results

- **The cut-off matters more than the model.** With a 5:1 cost ratio (accepting a bad payer vs. rejecting a good one), moving from 0.5 to a cost-minimising cut-off chosen on training data reduces test cost by 32–46%.
- **Distance-based GLMs match logistic regression but do not beat it.** Test AUC is 0.79 vs. 0.81, a difference too small to be conclusive with 250 test applicants.
- **The choice of distance changes the map.** Gower's distance is driven mainly by categorical variables, while Related Metric Scaling (RelMS) gives more weight to quantitative ones.
- **Robust distances reveal outliers.** Under 5% artificial contamination, only robust RelMS separates the outliers from the original applicants.

| Model (test sample) | Accuracy | Sensitivity | Specificity | AUC | Gini |
|---|---|---|---|---|---|
| DB-GLM, Gower (k = 19) | 0.760 | 0.480 | 0.880 | 0.792 | 0.583 |
| DB-GLM, RelMS (k = 15) | 0.764 | 0.507 | 0.874 | 0.794 | 0.589 |
| Logistic regression | 0.744 | 0.480 | 0.857 | 0.810 | 0.619 |

*Positive class: bad payer. Cut-off 0.5.*

![ROC curves on the test sample](part2_MDS_DB/figures_part2/roc_test.png)

![Mean cost per applicant by cut-off](part2_MDS_DB/figures_part2/corte_coste.png)

## Data

[Statlog (German Credit Data)](https://archive.ics.uci.edu/dataset/144), Prof. Hans Hofmann, UCI Machine Learning Repository (CC BY 4.0).

- 1,000 applicants: 700 good and 300 bad payers.
- 14 explanatory variables: 6 quantitative, 2 binary and 6 multiclass.
- Duration, credit amount and age are log-transformed because of their right skew.

## Part 1: Description and PCA

PCA on the six quantitative variables, using the correlation matrix.

- Four components explain 83.6% of the variance: credit size, applicant stability, financial burden, and number of credits vs. residence time.
- Correlations are weak apart from duration and amount (r = 0.62), so dimension reduction is limited.
- Leave-one-out analysis shows a very stable representation.
- PCA does not separate good from bad payers.

![PCA biplot](part1_PCA/figures_part1/fig_scores.png)

## Part 2: MDS and distance-based models

- **Metric MDS** with Gower's distance on all 14 variables. The distance is Euclidean, and 20 axes are needed to explain 80% of the variability.
- **Related Metric Scaling**, combining Mahalanobis (quantitative) and Hamming (categorical) distances.
- **Stability** by jackknife and **robustness** under contamination with outliers.
- **DB-GLM** with a logit link, with the effective rank chosen by GCV.
- **Cut-off selection** with the Kolmogorov–Smirnov statistic and misclassification costs.

![Gower vs. RelMS](part2_MDS_DB/figures_part2/mds_gower_relms.png)

![Effect of outliers on each metric](part2_MDS_DB/figures_part2/mds_contam.png)

![Training ROC curves and K-S cut-offs](part2_MDS_DB/figures_part2/corte_ks_roc.png)

## Repository structure

```
├── part1_PCA/
│   ├── task1_code.R
│   ├── figures_part1/
│   └── task1_multivariate_analysis_Carmen_Estevez_Carlos_Porter.pdf
├── part2_MDS_DB/
│   ├── task2_code.R
│   ├── funciones_MDS_DB.R      # Distance, MDS, stability and robustness functions
│   ├── fits_gower.rds          # Fitted DB-GLMs (Gower)
│   ├── fits_relms.rds          # Fitted DB-GLMs (RelMS)
│   ├── figures_part2/
│   └── task_2_multivariate_analysis_Carlos_Porter_Carmen_Estevez.pdf
├── german.data                 # UCI dataset
└── README.md
```

Full reports: [Part 1](part1_PCA/task1_multivariate_analysis_Carmen_Estevez_Carlos_Porter.pdf) · [Part 2](part2_MDS_DB/task_2_multivariate_analysis_Carlos_Porter_Carmen_Estevez.pdf)

## How to run

The current `dbstats` release requires R 4.5 or later.

```r
install.packages(c("ggplot2", "dplyr", "tidyr", "patchwork",
                   "ggrepel", "GGally", "dbstats"))

# Starting from the repository root
setwd("part1_PCA");       source("task1_code.R")
setwd("../part2_MDS_DB"); source("task2_code.R")
```

Part 2 takes several minutes because of the jackknife. If the `.rds` files are missing, the models are fitted again, which can take about an hour on a single core.

## Limitations

- **Data quality.** This version of the dataset has [documented coding errors](https://archive.ics.uci.edu/dataset/522/south+german+credit). In particular, the `ForeignWorker` and `PersonalStatus` labels are unreliable. The corrected *South German Credit* data should be used in any further work.
- **Asymmetric binaries.** Gower's similarity ignores joint absences in the two binary variables.
- **Transductive setup.** Distances were computed on all 1,000 applicants before the train/test split, so test predictors influence the metric (test labels are not used).
- **Single split.** Results come from one 750/250 split, without repeated cross-validation.
- **Sampling.** Bad payers are oversampled, so probabilities and cut-offs need recalibration before being applied to a real portfolio.
- **Rank grid.** For Gower, the selected rank (k = 19) is at the edge of the grid, and BIC prefers k = 14.

## References

- Cuadras, C. M. and Arenas, C. (1990). A distance-based model for prediction with mixed data. *Communications in Statistics: Theory and Methods*, 19, 2261–2279.
- Gower, J. C. and Hand, D. J. (1996). *Biplots*. Chapman and Hall.
- Costa, T., Boj, E. and Fortiana, J. (2012). Bondad de ajuste y elección del punto de corte en regresión logística basada en distancias. *Anales del Instituto de Actuarios Españoles*, 18, 19–40.
- Grané, A., Salini, S. and Verdolini, E. (2021). Robust multivariate analysis for mixed-type data. *Socio-Economic Planning Sciences*, 73, 100907.

## Acknowledgements

The functions in `funciones_MDS_DB.R` are based on course material from the Multivariate Analysis subject at UC3M.
