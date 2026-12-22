## =====================================================================
##  MULTIVARIATE ANALYSIS - German Credit Data (UCI Statlog)
##  Dataset description, preprocessing and PCA
##  Authors: Carmen Estevez Martinez and Carlos Porter Almaraz
##
##  HOW TO RUN
##  1. Put this script and "german.data" (UCI Statlog) in the same folder
##     and set it as the working directory.
##  2. source("task1_code.R")
##  Output: figures/ (PNG files), results.rds and the objects `res`
##  (numerical results), `tab` (tables) and `fig` (figure paths).
##
##  STYLE: the functions in section 0b are R translations of the Matlab
##  functions shown in the slides (eigsort, intercorrelations, myheatmap,
##  comp2, PCAcovstability / PCAcorrstability). The same matrix algebra is
##  used: centering matrix H, S with divisor n, R, Y = X*T, Y2 = X*inv(s)*T2.
##
##  Required packages: ggplot2, dplyr, tidyr, patchwork, ggrepel, GGally
##  install.packages(c("ggplot2","dplyr","tidyr","patchwork","ggrepel","GGally"))
## =====================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr)
  library(patchwork); library(ggrepel); library(GGally)
})
set.seed(2026)

## ---------------------------------------------------------------------
## 0. General parameters and plot style
## ---------------------------------------------------------------------
data_file <- "german.data"
if (!file.exists(data_file)) stop("german.data not found in the working directory")
dir.create("figures", showWarnings = FALSE)

col_good <- "#2a78d6"   # blue   -> Good risk
col_bad  <- "#eb6834"   # orange -> Bad risk
col_tar  <- c(Good = col_good, Bad = col_bad)
ink      <- "#0b0b0b"; ink2 <- "#52514e"

theme_set(theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "#e6e5e1", linewidth = .3),
        axis.text = element_text(colour = ink2), axis.title = element_text(colour = ink2),
        strip.text = element_text(colour = ink, face = "bold"),
        plot.title = element_text(colour = ink, face = "bold", size = 10.5),
        legend.position = "bottom", legend.title = element_blank()))

save_fig <- function(p, name, w, h) {
  f <- file.path("figures", paste0(name, ".png"))
  ggsave(f, p, width = w, height = h, dpi = 300, bg = "white")
  f
}
fig <- list(); tab <- list(); res <- list()

## ---------------------------------------------------------------------
## 0b. FUNCTIONS (R translations of the Matlab functions in the slides)
## ---------------------------------------------------------------------

## eigsort.m: eigenvalues sorted in decreasing order (and their eigenvectors)
eigsort <- function(a) {
  e <- eigen(a, symmetric = TRUE); i <- order(e$values, decreasing = TRUE)
  list(v = e$vectors[, i, drop = FALSE], d = e$values[i])
}

## intercorrelations.m: intercorrelation measures q1-q6 (without the plot)
intercorrelations <- function(X) {
  p <- ncol(X); R <- cor(X); lambda <- eigen(R)$values; rjj <- diag(solve(R))
  c(q1 = (1 - min(lambda) / max(lambda))^(p + 2), q2 = 1 - p / sum(1 / lambda),
    q3 = 1 - sqrt(det(R)), q4 = (max(lambda) / p)^(3 / 2),
    q5 = (1 - min(lambda) / p)^5, q6 = sum((1 - 1 / rjj) / p))
}

## myheatmap.m: heatmap with the colour map used in class (blue - white - pink/purple)
mymap <- rgb(c(0, 0, 0, .4, 1, 1, 1, .5, .4), c(0, .2, .4, .8, 1, .6, .2, 0, 0),
             c(.5, .6, 1, 1, 1, 1, .8, .5, .4))
myheatmap <- function(R, limits = c(-1, 1), digits = 2, size = 3, cols = mymap, rotate = 25) {
  rl <- as.data.frame(as.table(as.matrix(R))); names(rl) <- c("b", "a", "r")   # Var1 = rows, Var2 = columns
  rl$a <- factor(rl$a, levels = colnames(R)); rl$b <- factor(rl$b, levels = rev(rownames(R)))
  ggplot(rl, aes(a, b, fill = r)) + geom_tile(colour = "white", linewidth = .6) +
    geom_text(aes(label = formatC(r, format = "f", digits = digits),
                  colour = abs(r) > .6 * max(abs(limits))), size = size) +
    scale_colour_manual(values = c("TRUE" = "white", "FALSE" = ink), guide = "none") +
    scale_fill_gradientn(colours = cols, limits = limits) + coord_equal() +
    labs(x = NULL, y = NULL, fill = NULL) +
    theme(axis.text.x = element_text(angle = rotate, hjust = 1), legend.position = "right",
          panel.grid = element_blank())
}

## comp2.m: principal components from S (T1) and from R (T2)
comp2 <- function(X) {
  n <- nrow(X); p <- ncol(X)
  H <- diag(n) - matrix(1, n, n) / n; X <- H %*% X          # centred data
  S <- cov(X) * (n - 1) / n; R <- cor(X)                     # S with divisor n (as cov(X,1))
  fixsign <- function(T) { for (j in 1:ncol(T)) { k <- which.max(abs(T[, j])); if (T[k, j] < 0) T[, j] <- -T[, j] }; T }
  e1 <- eigsort(S); T1 <- fixsign(e1$v); D1 <- e1$d
  acum1 <- cumsum(D1 / sum(D1) * 100); Y1 <- X %*% T1
  e2 <- eigsort(R); T2 <- fixsign(e2$v); D2 <- e2$d
  acum2 <- cumsum(D2 / p * 100)
  s <- diag(sqrt(diag(S))); Y2 <- X %*% solve(s) %*% T2     # standardised variables
  list(T1 = T1, D1 = D1, Y1 = Y1, acum1 = acum1, T2 = T2, D2 = D2, Y2 = Y2, acum2 = acum2)
}

## PCAcovstability.m / PCAcorrstability.m: leave-one-out (jackknife) stability study.
## Same as the code in the slides except for the sign control: instead of forcing
## T(1,j)>0 (unstable when the first weight is almost 0) the sign of each component
## is aligned with the one of the full PCA; the distances do not depend on the sign.
PCAcovstability <- function(X) {
  n <- nrow(X); p <- ncol(X)
  H <- diag(n) - matrix(1, n, n) / n; X <- H %*% X
  S <- cov(X) * (n - 1) / n; e <- eigsort(S); T <- e$v
  Y <- X %*% T
  v <- matrix(0, n, n)
  for (i in 1:n) {
    Xi <- X[-i, , drop = FALSE]; Si <- cov(Xi) * (n - 2) / (n - 1)
    Ti <- eigsort(Si)$v
    sg <- sign(colSums(Ti * T)); sg[sg == 0] <- 1; Ti <- sweep(Ti, 2, sg, "*")
    Yi <- Xi %*% Ti; y <- X[i, , drop = FALSE] %*% Ti
    Yplus <- rbind(Yi[seq_len(i - 1), , drop = FALSE], y, Yi[seq_len(n - i) + (i - 1), , drop = FALSE])
    v[, i] <- sqrt(rowSums((Yplus - Y)^2))            # Euclidean distance of each unit among configurations
  }
  Rad <- cbind(min = apply(v, 1, min), max = apply(v, 1, max),
               p50 = apply(v, 1, quantile, .50), p75 = apply(v, 1, quantile, .75),
               p90 = apply(v, 1, quantile, .90), p95 = apply(v, 1, quantile, .95))
  rowsummary <- rbind(mean = colMeans(Rad), std = apply(Rad, 2, sd),
                      median = apply(Rad, 2, median), mad = apply(Rad, 2, mad, constant = 1))
  list(rowsummary = rowsummary, Rad = Rad, v = v, Y = Y)
}
PCAcorrstability <- function(X) PCAcovstability(scale(X))

## ---------------------------------------------------------------------
## 1. Reading and recoding (21 original columns -> 15 selected)
## ---------------------------------------------------------------------
raw <- read.table(data_file, stringsAsFactors = FALSE)
names(raw) <- paste0("V", 1:21)
res$n_raw <- nrow(raw); res$p_raw <- ncol(raw)
res$n_na  <- sum(is.na(raw)); res$n_dup <- sum(duplicated(raw))

lab <- function(x, codes, labels) factor(x, levels = codes, labels = labels)

df <- data.frame(
  ## 6 quantitative variables
  Duration        = raw$V2,    # months
  CreditAmount    = raw$V5,    # DM
  InstallmentRate = raw$V8,    # % of disposable income (1-4)
  ResidenceSince  = raw$V11,   # years at present residence (1-4)
  Age             = raw$V13,   # years
  ExistingCredits = raw$V16,   # number of credits at this bank (1-4)
  ## 2 binary variables
  Telephone       = lab(raw$V19, c("A191","A192"), c("No","Yes")),
  ForeignWorker   = lab(raw$V20, c("A201","A202"), c("Yes","No")),
  ## 6 multiclass variables
  CheckingAccount = lab(raw$V1, c("A11","A12","A13","A14"),
                        c("<0 DM","0-200 DM",">=200 DM","No account")),
  CreditHistory   = lab(raw$V3, c("A30","A31","A32","A33","A34"),
                        c("No credits/all paid","All paid (this bank)",
                          "Existing paid duly","Past delay","Critical/other credits")),
  Purpose         = lab(raw$V4, c("A40","A41","A42","A43","A44","A45","A46","A48","A49","A410"),
                        c("New car","Used car","Furniture","Radio/TV","Appliances",
                          "Repairs","Education","Retraining","Business","Others")),
  Employment      = lab(raw$V7, c("A71","A72","A73","A74","A75"),
                        c("Unemployed","<1 yr","1-4 yrs","4-7 yrs",">=7 yrs")),
  PersonalStatus  = lab(raw$V9, c("A91","A92","A93","A94"),
                        c("Male div./sep.","Female div./sep./married","Male single",
                          "Male married/widowed")),
  Housing         = lab(raw$V15, c("A151","A152","A153"), c("Rent","Own","For free")),
  ## target variable (binary)
  Target          = lab(raw$V21, c(1, 2), c("Good","Bad"))
)

qn   <- c("Duration","CreditAmount","InstallmentRate","ResidenceSince","Age","ExistingCredits")
mult <- c("CheckingAccount","CreditHistory","Purpose","Employment","PersonalStatus","Housing")
catv <- c("Telephone","ForeignWorker", mult)         # 8 explanatory categorical variables
res$n <- nrow(df); res$p <- ncol(df)
res$target_tab <- table(df$Target)

## ---------------------------------------------------------------------
## 2. Summary table of the 15 variables
## ---------------------------------------------------------------------
tab$vars <- data.frame(
  Variable = c(qn, "Telephone","ForeignWorker", mult, "Target"),
  Attr = c("A2","A5","A8","A11","A13","A16","A19","A20","A1","A3","A4","A7","A9","A15","Class"),
  Type = c("Quantitative (continuous)","Quantitative (continuous)","Quantitative (ordinal, 1-4)",
           "Quantitative (ordinal, 1-4)","Quantitative (discrete)","Quantitative (count, 1-4)",
           "Binary","Binary", rep("Multiclass", 6), "Binary (target)"),
  Description = c("Credit duration (months)","Credit amount (DM)",
                  "Instalment rate (% of disposable income)","Years at present residence",
                  "Age (years)","Number of existing credits at this bank",
                  "Telephone registered in customer's name","Foreign worker",
                  "Status of checking account","Credit history","Purpose of the credit",
                  "Present employment since","Personal status and sex","Housing",
                  "Credit risk (Good = 700, Bad = 300)"),
  Levels = c("4-72","250-18424","1-4","1-4","19-75","1-4","2","2",
             nlevels(df$CheckingAccount), nlevels(df$CreditHistory), nlevels(df$Purpose),
             nlevels(df$Employment), nlevels(df$PersonalStatus), nlevels(df$Housing), "2"),
  stringsAsFactors = FALSE)

## ---------------------------------------------------------------------
## 3. Discarded variables (21 -> 15): justification with figures
## ---------------------------------------------------------------------
modal_pct <- function(x) { t <- table(x); c(names(t)[which.max(t)], round(100 * max(t) / sum(t), 1)) }
mp <- function(v) modal_pct(raw[[v]])

tab$drop <- data.frame(
  Attr = c("A18","A10","A14","A12","A6","A17"),
  Variable = c("People liable to provide maintenance","Other debtors / guarantors",
               "Other instalment plans","Property","Savings account / bonds","Job"),
  Type = c("Quantitative","Multiclass","Multiclass","Multiclass","Multiclass","Multiclass"),
  Modal = c(paste0(mp("V18")[2], "% (value ", mp("V18")[1], ")"),
            paste0(mp("V10")[2], "% (None)"), paste0(mp("V14")[2], "% (None)"),
            paste0(mp("V12")[2], "% (car/other; no dominant level)"),
            paste0(mp("V6")[2], "% (< 100 DM)"), paste0(mp("V17")[2], "% (skilled employee)")),
  Reason = c("Dominant value", "Dominant category", "Dominant category",
             "Overlaps with Housing", "Overlaps with Checking account", "Overlaps with Employment"),
  stringsAsFactors = FALSE)
res$v18_pct1 <- round(100 * mean(raw$V18 == 1), 1)

## ---------------------------------------------------------------------
## 4. Descriptive statistics of the quantitative variables and transformations
## ---------------------------------------------------------------------
skew <- function(x) { m <- mean(x); mean((x - m)^3) / mean((x - m)^2)^1.5 }
X <- as.matrix(df[qn])

desc <- data.frame(
  Variable = qn,
  Mean = colMeans(X), SD = apply(X, 2, function(x) sqrt(mean((x - mean(x))^2))),
  Median = apply(X, 2, median),
  Min = apply(X, 2, min), Max = apply(X, 2, max),
  Variance = apply(X, 2, function(x) mean((x - mean(x))^2)),   # divisor n, as S in class
  Skewness = apply(X, 2, skew),
  Outliers = sapply(qn, function(v) length(boxplot.stats(df[[v]])$out)),
  row.names = NULL)

## Transformation rule (Chapter 1, sec. 7): strong positive skewness (|g1| > 1) -> log.
## It is applied only to the continuous variables; the discrete 1-4 scales
## (InstallmentRate, ResidenceSince, ExistingCredits) are NOT transformed: a log on
## 4 levels has no clear meaning and only distorts the ordinal scale.
cont_vars <- c("Duration", "CreditAmount", "Age")
tr_vars <- cont_vars[abs(desc$Skewness[match(cont_vars, qn)]) > 1]
res$tr_vars <- tr_vars
dfT <- df
dfT[tr_vars] <- lapply(df[tr_vars], log)
XT <- as.matrix(dfT[qn])
qlab_t <- ifelse(qn %in% tr_vars, paste0("log(", qn, ")"), qn)
colnames(XT) <- qlab_t

desc$Skew_after <- apply(XT, 2, skew)
desc$Out_after  <- sapply(seq_along(qn), function(j) length(boxplot.stats(XT[, j])$out))
tab$desc <- desc

## ---------------------------------------------------------------------
## 5. Mean vector, covariances, correlations, variances, q1-q6
## ---------------------------------------------------------------------
res$meanvec <- colMeans(X)
n <- nrow(df)
S_raw <- cov(X) * (n - 1) / n; R_raw <- cor(X)       # S with divisor n (cov(X,1) in Matlab)
S_t   <- cov(XT) * (n - 1) / n; R_t <- cor(XT)
res$S_raw <- S_raw; res$R_raw <- R_raw; res$S_t <- S_t; res$R_t <- R_t
res$detS_raw <- det(S_raw); res$trS_raw <- sum(diag(S_raw))
res$detS_t   <- det(S_t);   res$trS_t   <- sum(diag(S_t))
res$vif <- diag(solve(R_t))                          # variance inflation factors

tab$q <- rbind(Raw = intercorrelations(X), Transformed = intercorrelations(XT))

## ---------------------------------------------------------------------
## 6. Categorical variables: frequencies and default rate
## ---------------------------------------------------------------------
tab$freq <- do.call(rbind, lapply(catv, function(v) {
  t <- table(df[[v]]); bad <- tapply(df$Target == "Bad", df[[v]], mean)
  data.frame(Variable = v, Category = names(t), n = as.integer(t),
             Pct = 100 * as.numeric(t) / nrow(df), PctBad = 100 * as.numeric(bad),
             stringsAsFactors = FALSE)
}))

## ---------------------------------------------------------------------
## 7. PCA (correlation matrix, transformed variables)
## ---------------------------------------------------------------------
p <- ncol(XT); n <- nrow(XT)
Z <- scale(XT)
cp  <- comp2(XT)                    # PCA from R of the transformed data (T2, D2, Y2)
cpS <- comp2(X)                     # PCA from S of the raw data (T1), for comparison
lambda <- cp$D2; Tm <- cp$T2
dimnames(Tm) <- list(qlab_t, paste0("PC", 1:p))
CC <- sweep(Tm, 2, sqrt(lambda), "*")                # corr(Y_j, X_i) = t_ij sqrt(lambda_j)
Y  <- cp$Y2; colnames(Y) <- paste0("PC", 1:p)
stopifnot(max(abs(cor(Y, Z) - t(CC))) < 1e-8)        # check of property 4 (cross-correlations)

pct <- 100 * lambda / sum(lambda)
K <- 4                              # number of retained components (80% rule: PC1-PC4 = 83.6%)
res$K <- K
res$lambda <- lambda; res$pct <- pct; res$cum <- cumsum(pct)
res$kaiser  <- sum(lambda > 1); res$jolliffe <- sum(lambda > 0.7)
res$k80     <- which(cumsum(pct) >= 80)[1]
res$T <- Tm; res$CC <- CC
tab$eig <- data.frame(PC = paste0("PC", 1:p), Eigenvalue = lambda, Pct = pct, Cum = cumsum(pct),
                      Kaiser = ifelse(lambda > 1, "retain", "discard"),
                      Jolliffe = ifelse(lambda > 0.7, "retain", "discard"))

## PCA from S (raw data), for comparison (Chapter 2, sec. 7)
res$S_pct1 <- cpS$acum1[1]
res$S_w1   <- setNames(cpS$T1[, 1], qn)

## Mean scores of the groups on the K retained components
res$mean_scores <- t(sapply(c("Good", "Bad"), function(g) colMeans(Y[df$Target == g, 1:K])))

## ---------------------------------------------------------------------
## 8. Grouped data (Good vs Bad): PCA by group (Chapter 2, sec. 11, option iv)
## ---------------------------------------------------------------------
grp <- lapply(c("Good", "Bad"), function(g) {
  Xg <- XT[df$Target == g, ]
  e <- eigsort(cor(Xg)); Tg <- e$v
  sg <- sign(colSums(Tg * Tm)); sg[sg == 0] <- 1; Tg <- sweep(Tg, 2, sg, "*")   # sign aligned with the global PCA
  dimnames(Tg) <- list(qlab_t, paste0("PC", 1:p))
  list(l = e$d, T = Tg)
})
names(grp) <- c("Good", "Bad")
tab$group <- do.call(rbind, lapply(names(grp), function(g)
  data.frame(Group = g, n = sum(df$Target == g),
             lam1 = grp[[g]]$l[1], lam2 = grp[[g]]$l[2], lam3 = grp[[g]]$l[3], lam4 = grp[[g]]$l[4],
             cumK = 100 * sum(grp[[g]]$l[1:K]) / p)))
res$group_load <- lapply(1:K, function(k)
  data.frame(Variable = qlab_t, All = Tm[, k], Good = grp$Good$T[, k], Bad = grp$Bad$T[, k], row.names = NULL))

## ---------------------------------------------------------------------
## 9. Stability: leave-one-out jackknife (Chapter 2, sec. 10)
## ---------------------------------------------------------------------
Y2 <- Y[, 1:2]
st <- PCAcorrstability(XT)           # leave-one-out jackknife (distances in the p components)
Rad <- st$Rad
stab <- data.frame(unit = 1:n, PC1 = Y2[, 1], PC2 = Y2[, 2], p90 = Rad[, "p90"],
                   dist0 = sqrt(rowSums(Y2^2)), Target = df$Target)
res$stab <- stab
rs <- st$rowsummary
tab$stab <- data.frame(Statistic = rownames(rs), rs, row.names = NULL)
names(tab$stab) <- c("Statistic", "Min", "Max", "Median", "75th pct", "90th pct", "95th pct")
res$stab_cor <- cor(stab$p90, stab$dist0)       # Pearson correlation: radius vs distance to the origin
res$sd_pc <- sqrt(lambda[1:2])
res$top_unstable <- stab[order(-stab$p90), ][1:10, ]

## =====================================================================
## FIGURES
## =====================================================================

## F1. Distribution of the categorical variables (stacked by Target)
catlong <- do.call(rbind, lapply(catv, function(v)
  data.frame(Variable = v, Category = as.character(df[[v]]), Target = df$Target)))
catlong$Variable <- factor(catlong$Variable, levels = catv)
catlong <- catlong |> group_by(Variable, Category) |> mutate(tot = n()) |> ungroup() |>
  mutate(Category = reorder(paste(Variable, Category, sep = "|"), tot))
fig$cat <- save_fig(
  ggplot(catlong, aes(y = Category, fill = Target)) + geom_bar(width = .72, colour = "white", linewidth = .4) +
    scale_fill_manual(values = col_tar, breaks = c("Good", "Bad")) +
    scale_y_discrete(labels = function(x) sub(".*\\|", "", x)) +
    facet_wrap(~Variable, scales = "free", ncol = 2) +
    labs(x = "Number of applicants", y = NULL) + theme(panel.grid.major.y = element_blank()),
  "fig_cat", 7, 8)

## F2. Histograms before/after the transformation (only the transformed variables)
hl <- rbind(
  data.frame(df[tr_vars], version = "Raw") |> pivot_longer(-version, names_to = "var", values_to = "x"),
  data.frame(dfT[tr_vars], version = "log-transformed") |> pivot_longer(-version, names_to = "var", values_to = "x"))
hl$version <- factor(hl$version, levels = c("Raw", "log-transformed"))
hl$panel <- factor(paste0(hl$var, " (", ifelse(hl$version == "Raw", "raw", "log"), ")"),
                   levels = c(paste0(tr_vars, " (raw)"), paste0(tr_vars, " (log)")))
fig$hist <- save_fig(
  ggplot(hl, aes(x)) + geom_histogram(bins = 30, fill = col_good, colour = "white", linewidth = .2) +
    facet_wrap(~panel, scales = "free", ncol = length(tr_vars)) + labs(x = NULL, y = "Frequency"),
  "fig_hist", 7, 3.8)

## F3. Boxplots of the 6 standardised variables (transformed data)
zl <- as.data.frame(Z) |> pivot_longer(everything(), names_to = "var", values_to = "z")
zl$var <- factor(zl$var, levels = qlab_t)
fig$box <- save_fig(
  ggplot(zl, aes(var, z)) + geom_boxplot(fill = "#cfe0f6", colour = col_good, outlier.size = .7,
                                          outlier.colour = col_bad, linewidth = .4) +
    labs(x = NULL, y = "z-score") + theme(axis.text.x = element_text(angle = 20, hjust = 1)),
  "fig_box", 7, 3)

## F4. Heatmap of the correlation matrix (myheatmap)
fig$cor <- save_fig(myheatmap(R_t, size = 3), "fig_cor", 6, 4.4)

## F5. Scatterplot matrix conditioned on Target
dfP <- as.data.frame(XT)
short <- c("Duration\n(log)", "Amount\n(log)", "Instal.\nrate", "Resid.\nsince", "Age\n(log)", "Exist.\ncredits")
names(dfP) <- short
for (j in c(3, 4, 6)) dfP[[j]] <- dfP[[j]] + runif(n, -.18, .18)   # jitter only for plotting
dfP$Target <- df$Target
pm <- ggpairs(dfP, columns = 1:6, aes(colour = Target, fill = Target),
              lower = list(continuous = wrap("points", alpha = .22, size = .45)),
              diag  = list(continuous = wrap("densityDiag", alpha = .35, linewidth = .3)),
              upper = list(continuous = wrap("cor", size = 2.6)),
              progress = FALSE) +
  scale_colour_manual(values = col_tar) + scale_fill_manual(values = col_tar) +
  theme(axis.text = element_text(size = 6), strip.text = element_text(size = 6.5),
        panel.grid.major = element_blank())
fig$pairs <- save_fig(pm, "fig_pairs", 7, 6.6)

## F6. Scree plot + cumulative variance
sd_ <- data.frame(k = 1:p, lambda = lambda, cum = cumsum(pct))
p1 <- ggplot(sd_, aes(k, lambda)) +
  geom_hline(yintercept = 1, colour = ink2, linewidth = .4) +
  geom_hline(yintercept = .7, colour = ink2, linewidth = .4, linetype = "dashed") +
  geom_line(colour = col_good, linewidth = .8) + geom_point(colour = col_good, size = 2.4) +
  annotate("text", x = 1, y = 1.07, label = "Kaiser (1)", hjust = 0, size = 3, colour = ink2) +
  annotate("text", x = 1, y = .63, label = "Jolliffe (0.7)", hjust = 0, size = 3, colour = ink2) +
  scale_x_continuous(breaks = 1:p) + labs(x = "Principal component", y = "Eigenvalue", title = "Scree plot")
p2 <- ggplot(sd_, aes(k, cum)) +
  geom_hline(yintercept = 80, colour = ink2, linewidth = .4, linetype = "dashed") +
  geom_line(colour = col_good, linewidth = .8) + geom_point(colour = col_good, size = 2.4) +
  annotate("text", x = 1, y = 83.5, label = "80%", hjust = 0, size = 3, colour = ink2) +
  scale_x_continuous(breaks = 1:p) + ylim(0, 100) +
  labs(x = "Number of components", y = "Cumulative variance (%)", title = "Explained variability")
fig$scree <- save_fig(p1 + p2, "fig_scree", 7, 3.1)

## F7. Cross-correlations PC1-PC4 (variable x component)
ccl <- as.data.frame(CC[, 1:K]) |> mutate(var = factor(rownames(CC), levels = rev(qlab_t))) |>
  pivot_longer(-var, names_to = "PC", values_to = "r")
ccl$sign <- ifelse(ccl$r >= 0, "positive", "negative")
fig$load <- save_fig(
  ggplot(ccl, aes(r, var, fill = sign)) + geom_col(width = .7) + geom_vline(xintercept = 0, linewidth = .3) +
    geom_text(aes(label = sprintf("%.2f", r), hjust = ifelse(r >= 0, -.15, 1.15)), size = 2.8, colour = ink) +
    scale_fill_manual(values = c(positive = col_good, negative = col_bad)) +
    scale_x_continuous(limits = c(-1.2, 1.2), breaks = c(-1, -.5, 0, .5, 1)) +
    facet_wrap(~PC, ncol = 2) + labs(x = "corr(PC, variable)", y = NULL) + theme(legend.position = "none"),
  "fig_load", 7, 4.8)

## F8. Representation of the individuals (PC1-PC2) + variables as arrows (biplot)
arrow_k <- 3.2
ar <- data.frame(var = qlab_t, x = CC[, 1] * arrow_k, y = CC[, 2] * arrow_k)
sc12 <- data.frame(PC1 = Y[, 1], PC2 = Y[, 2], Target = df$Target)
fig$scores <- save_fig(
  ggplot(sc12, aes(PC1, PC2)) +
    geom_point(aes(colour = Target), alpha = .35, size = 1.1) +
    stat_ellipse(aes(colour = Target), level = .9, linewidth = .7) +
    geom_segment(data = ar, aes(x = 0, y = 0, xend = x, yend = y), inherit.aes = FALSE, linewidth = .45,
                 colour = ink, arrow = arrow(length = unit(.13, "cm"))) +
    geom_label_repel(data = ar, aes(x, y, label = var), inherit.aes = FALSE, size = 3, colour = ink,
                     fill = alpha("white", .85), label.size = 0, box.padding = .5, point.padding = .2,
                     force = 6, min.segment.length = 0, segment.colour = "#8a8984", seed = 7) +
    scale_colour_manual(values = col_tar, breaks = c("Good", "Bad")) + coord_equal() +
    labs(x = sprintf("PC1 (%.1f%%)", pct[1]), y = sprintf("PC2 (%.1f%%)", pct[2])),
  "fig_scores", 6.6, 5.4)

## F9. Stability: 90% stability regions of the 10 least stable units + radius distribution
top <- res$top_unstable
zoom <- 10   # the radii (~0.02) are tiny: the circles are drawn magnified x10
circ <- do.call(rbind, lapply(1:nrow(top), function(i)
  data.frame(unit = top$unit[i], x = top$PC1[i] + zoom * top$p90[i] * cos(seq(0, 2 * pi, length.out = 100)),
             y = top$PC2[i] + zoom * top$p90[i] * sin(seq(0, 2 * pi, length.out = 100)))))
s1 <- ggplot(stab, aes(PC1, PC2)) + geom_point(colour = "#b9b8b2", size = .7, alpha = .6) +
  geom_path(data = circ, aes(x, y, group = unit), colour = col_bad, linewidth = .45) +
  geom_point(data = top, colour = col_bad, size = 1.2) +
  geom_text_repel(data = top, aes(label = unit), size = 2.6, colour = ink, seed = 1, min.segment.length = .1) +
  coord_equal() + labs(title = "90% stability regions (radii x10)")
s2 <- ggplot(stab, aes(p90)) + geom_histogram(bins = 40, fill = col_good, colour = "white", linewidth = .2) +
  labs(x = "90th percentile of the distance (radius)", y = "Number of units", title = "Radius distribution")
fig$stab <- save_fig(s1 + s2 + plot_layout(widths = c(1.15, 1)), "fig_stab", 7, 3.5)

saveRDS(list(res = res, tab = tab, fig = fig), "results.rds")
if (interactive()) { print(tab$q); print(round(lambda, 3)); print(round(CC[, 1:K], 2)) }
