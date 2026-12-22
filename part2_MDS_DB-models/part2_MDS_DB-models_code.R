## =====================================================================
##  MULTIVARIATE ANALYSIS - German Credit Data (UCI Statlog)
##  Multidimensional scaling (MDS) and DB-models
##  Authors: Carlos Porter Almaraz and Carmen Estevez Martinez
##
##  HOW TO RUN
##  Set the folder containing this script, "funciones_MDS_DB.R" and
##  "german.data" as the working directory, then source("task2_code.R").
##  Packages: ggplot2, patchwork, ggrepel, dbstats
##  The fitted DB-GLMs are read from the .rds files; if they are missing
##  they are fitted again (this takes a while).
## =====================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(dbstats)
})
set.seed(2026)
# Helper functions
source("functions_MDS_DB.R")

## ---------------------------------------------------------------------
## 0. General parameters and plot style
## ---------------------------------------------------------------------
data_file <- "german.data"
if (!file.exists(data_file)) stop("german.data not found in the working directory")
dir.create("figures", showWarnings = FALSE)

col_good <- "#2a78d6"   # blue   -> Good risk
col_bad  <- "#eb6834"   # orange -> Bad risk
col_tar  <- c(Good = col_good, Bad = col_bad)
sc_risk_col  <- scale_colour_manual(name = "Credit risk", values = col_tar,
                                    breaks = c("Good", "Bad"), labels = c("Good payer", "Bad payer"))
sc_risk_fill <- scale_fill_manual(name = "Credit risk", values = col_tar,
                                  breaks = c("Good", "Bad"), labels = c("Good payer", "Bad payer"))
ink      <- "#0b0b0b"; ink2 <- "#52514e"

theme_set(theme_minimal(base_size = 10) +
            theme(panel.grid.minor = element_blank(),
                  panel.grid.major = element_line(colour = "#e6e5e1", linewidth = .3),
                  axis.text = element_text(colour = ink2), axis.title = element_text(colour = ink2),
                  strip.text = element_text(colour = ink, face = "bold"),
                  plot.title = element_text(colour = ink, face = "bold", size = 10.5),
                  legend.position = "bottom", legend.title = element_text(colour = ink2, size = 9)))

save_fig <- function(p, name, w, h) {
  f <- file.path("figures", paste0(name, ".png"))
  ggsave(f, p, width = w, height = h, dpi = 300, bg = "white")
  f
}
fig <- list(); tab <- list(); res <- list()


## ---------------------------------------------------------------------
## 1. Reading and recoding (21 original columns -> 15 selected)
## ---------------------------------------------------------------------
raw <- read.table(data_file, stringsAsFactors = FALSE)
names(raw) <- paste0("V", 1:21)
res$n_raw <- nrow(raw); res$p_raw <- ncol(raw)
res$n_na  <- sum(is.na(raw)); res$n_dup <- sum(duplicated(raw))
res$n_na
res$n_dup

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
  # Coded 0/1. Telephone: 1 = A192 (yes). ForeignWorker: 1 = A202, labelled "no" in
  # german.doc (UCI documents errors in this coding; see "South German Credit").
  # Gower treats both as asymmetric binaries: joint 0-0 matches are ignored.
  Telephone       = as.numeric(lab(raw$V19, c("A191","A192"), c(0,1))) - 1,
  ForeignWorker   = as.numeric(lab(raw$V20, c("A201","A202"), c(1,0))) - 1,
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
res$target_tab
p1 = 6; p2 = 2; p3 = 6

# Log-transformation for strongly skewed continuous variables (consistent with Task 1)
skew <- sapply(df[qn], function(x) mean((x - mean(x))^3) / sd(x)^3)
skew_vars <- names(skew)[abs(skew) > 1 & sapply(df[qn], function(x) length(unique(x)) > 4)]
for (v in skew_vars) df[[v]] <- log(df[[v]])
# From here on the transformed variables are called log(Duration), log(CreditAmount), log(Age)
names(df)[match(skew_vars, names(df))] <- paste0("log(", skew_vars, ")")
qn[qn %in% skew_vars] <- paste0("log(", qn[qn %in% skew_vars], ")")
skew_vars

## ---------------------------------------------------------------------
## 2. MDS
## ---------------------------------------------------------------------


# 2.1 Build the square distance matrix

X = df[,-ncol(df)]
y = as.numeric(df[,ncol(df)]) - 1
cls = df[,ncol(df)]
S = gower2(X, p1, p2, p3) # Gower distance matrix
D2 = 2*(1-S)  # Square distance matrix

# Checks
dim(S)                     # 1000 x 1000
isSymmetric(S)             # TRUE
all(diag(S) == 1)          # TRUE
range(S)                   # within [0, 1]


# 2.2 MDS plots:

# MDS using D2:
mds = coorp(D2)
sum(mds$vaps < -1e-8)                  # negative eigenvalues (should be 0)
ncol(mds$Y)                            # number of axes with positive eigenvalue
round(mds$percent[1:10], 1)
sum(mds$percent)
round(mds$acum[c(2, 3, 5, 10, 20, 30)], 1)
sapply(c(50, 80, 90), function(p) which(mds$acum >= p)[1])   # axes needed for 50/80/90 %

clase <- factor(ifelse(y == 1, "Bad", "Good"), levels = c("Good", "Bad"))

# Fig A: scree and cumulative variability (how many axes?)
df_scree <- data.frame(
  eje  = 1:30,
  perc = mds$percent[1:30],
  acum = mds$acum[1:30]
)

p_a1 <- ggplot(df_scree, aes(x = eje, y = perc)) +
  geom_line(colour = ink2, linewidth = 0.5) +
  geom_point(colour = ink, size = 1.8) +
  labs(title = "Individual variability", x = "Axis", y = "% of variability")

p_a2 <- ggplot(df_scree, aes(x = eje, y = acum)) +
  geom_hline(yintercept = 80, linetype = "dashed", colour = col_bad, linewidth = 0.6) +
  geom_line(colour = ink2, linewidth = 0.5) +
  geom_point(colour = ink, size = 1.8) +
  labs(title = "Cumulative variability", x = "Axis", y = "Cumulative %")

fig$figA <- p_a1 + p_a2
save_fig(fig$figA, "figA_scree", w = 8, h = 3.5)


# Fig B: maps for the pairs of axes (1-2, 1-3, 2-3, 2-6)
df_Y <- as.data.frame(mds$Y[, 1:6])
colnames(df_Y) <- paste0("PCo", 1:6)
df_Y$clase <- clase

pares <- list(c(1, 2), c(1, 3), c(2, 3), c(2, 6))
plots_B <- lapply(pares, function(p) {
  ejex <- paste0("PCo", p[1])
  ejey <- paste0("PCo", p[2])
  ggplot(df_Y, aes(x = .data[[ejex]], y = .data[[ejey]], colour = clase)) +
    geom_point(alpha = 0.5, size = 1.3) +
    sc_risk_col +
    labs(title = paste(ejex, "vs", ejey), x = ejex, y = ejey)
})

fig$figB <- wrap_plots(plots_B, ncol = 2) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

save_fig(fig$figB, "figB_mapas", w = 7.5, h = 7)


# Fig C: densities by class (axes 1, 2, 3, 6)
ejes_C <- c(1, 2, 3, 6)
plots_C <- lapply(ejes_C, function(j) {
  eje <- paste0("PCo", j)
  ggplot(df_Y, aes(x = .data[[eje]], colour = clase, fill = clase)) +
    geom_density(alpha = 0.15, linewidth = 0.9) +
    sc_risk_col +
    sc_risk_fill +
    labs(title = eje, x = NULL, y = "Density")
})

fig$figC <- wrap_plots(plots_C, ncol = 2) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

save_fig(fig$figC, "figC_dens", w = 7.5, h = 7)


# Fig D: scatterplot matrix of the first 5 axes
plots_D <- list()
for (i in 1:5) {
  for (j in 1:5) {
    ejex <- paste0("PCo", j)
    ejey <- paste0("PCo", i)
    if (i == j) {
      p_sub <- ggplot(df_Y, aes(x = .data[[ejex]], colour = clase, fill = clase)) +
        geom_density(alpha = 0.15, linewidth = 0.7) +
        sc_risk_col +
        sc_risk_fill +
        labs(title = ejex, x = NULL, y = NULL) +
        theme(axis.text = element_blank(), plot.title = element_text(size = 9, hjust = 0.5))
    } else {
      p_sub <- ggplot(df_Y, aes(x = .data[[ejex]], y = .data[[ejey]], colour = clase)) +
        geom_point(alpha = 0.4, size = 0.7) +
        sc_risk_col +
        labs(x = NULL, y = NULL) +
        theme(axis.text = element_blank())
    }
    plots_D[[length(plots_D) + 1]] <- p_sub
  }
}

fig$figD <- wrap_plots(plots_D, ncol = 5) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

save_fig(fig$figD, "figD_pairs", w = 8, h = 8)


# 2.3 .- Interpretation of principal coordinates:

Y <- mds$Y
pcuant <- p1; pnominal <- p2 + p3
corr_table <- correlaciones2(X, Y[, 1:3], pcuant, pnominal)
tab$corr_ejes <- round(corr_table, 2)
print(tab$corr_ejes)

# Heatmap
df_cor <- data.frame(
  variable = factor(rep(rownames(corr_table), 3), levels = rev(rownames(corr_table))),
  eje      = rep(colnames(corr_table), each = nrow(corr_table)),
  valor    = as.vector(corr_table),
  tipo     = factor(rep(c(rep("Pearson", pcuant), rep("Cramér's V", pnominal)), 3),
                    levels = c("Pearson", "Cramér's V")))
fig$mds_corr <- ggplot(df_cor, aes(eje, variable, fill = valor)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", valor)), size = 2.8, colour = ink) +
  scale_fill_gradient2(low = "#762a83", mid = "#f7f7f7", high = "#1b7837",
                       midpoint = 0, limits = c(-1, 1)) +     # colours different from the class colours
  facet_grid(tipo ~ ., scales = "free_y", space = "free_y") +  # signed Pearson kept apart from unsigned V
  labs(x = NULL, y = NULL, title = "Association between variables and principal coordinates") +
  theme(legend.position = "right", strip.text.y = element_text(angle = 0))
save_fig(fig$mds_corr, "mds_corr", 6, 6)

# Most influential variables
top <- lapply(1:3, function(j) names(sort(abs(corr_table[, j]), decreasing = TRUE))[1:4])
names(top) <- colnames(corr_table)
print(top)                                                      # 4 variables most associated with each axis
print(round(corr_table[top$PCo1, 1], 2))                        # their value and sign on PCo1

# Plot by values of variables
plot_cond <- function(var, axes = c(1, 2), nbins = 3) {
  x <- X[[var]]
  if (var %in% names(X)[1:p1]) {                                # quantitative
    g <- if (length(unique(x)) <= 6) factor(x) else             # few values: one group per value
      cut(x, unique(quantile(x, seq(0, 1, length.out = nbins + 1))),
          include.lowest = TRUE, dig.lab = 3)                   # otherwise, quantile bins
    esc <- scale_colour_viridis_d(end = .9)
  } else {                                                      # nominal
    g <- factor(x)
    esc <- scale_colour_manual(values = hcl.colors(nlevels(g), "Dark 3"))
  }
  ggplot(data.frame(px = Y[, axes[1]], py = Y[, axes[2]], g = g), aes(px, py, colour = g)) +
    geom_point(alpha = .6, size = 1) + esc + coord_equal() +
    labs(x = paste0("PCo", axes[1]), y = paste0("PCo", axes[2]), title = var, colour = NULL) +
    guides(colour = guide_legend(override.aes = list(alpha = 1, size = 2)))
}

# Automatic choice: the 2 variables most associated with PCo1 and PCo2
vars_cond <- unique(c(top$PCo1[1:2], top$PCo2[1:2]))
print(vars_cond)
fig$mds_cond <- wrap_plots(lapply(vars_cond, plot_cond), ncol = 2)
save_fig(fig$mds_cond, "mds_cond", 8, 7)



# 2.3b .- Partial influence of the variables (Gower's interpolation formula)
# Non-linear biplot (Gower & Hand, 1996): an individual of reference (median / mode)
# moves along ONE variable at a time and each position is projected on the MDS map.
# The curve drawn is the partial influence of that variable on the configuration.

mode_of <- function(x) names(which.max(table(x)))

ref <- X[1, , drop = FALSE]
for (v in names(X)) {
  if (is.factor(X[[v]])) {
    ref[[v]] <- factor(mode_of(X[[v]]), levels = levels(X[[v]]))
  } else if (v %in% names(X)[1:p1]) {
    ref[[v]] <- median(X[[v]])
  } else {
    ref[[v]] <- as.numeric(mode_of(X[[v]]))
  }
}

grid_of <- function(v) {
  x <- X[[v]]
  if (is.factor(x)) return(levels(x))
  if (length(unique(x)) <= 6) return(sort(unique(x)))
  seq(min(x), max(x), length.out = 15)
}

rows <- list(); meta <- list()
for (v in names(X)) {
  gv <- grid_of(v)
  for (k in seq_along(gv)) {
    r <- ref
    r[[v]] <- if (is.factor(X[[v]])) factor(gv[k], levels = levels(X[[v]])) else as.numeric(gv[k])
    rows[[length(rows) + 1]] <- r
    meta[[length(meta) + 1]] <- data.frame(variable = v, valor = as.character(gv[k]), orden = k)
  }
}
virt <- do.call(rbind, rows); rownames(virt) <- NULL
meta <- do.call(rbind, meta)

# Gower similarities between each virtual unit and the n real units
# (the virtual values lie inside the observed ranges, so the Gower ranges do not change)
n_obs  <- nrow(X); n_virt <- nrow(virt)
S_aug  <- gower2(rbind(X, virt), p1, p2, p3)
d2_new <- 2 * (1 - S_aug[n_obs + seq_len(n_virt), seq_len(n_obs)])   # n_virt x n_obs

# Gower's interpolation: y_new = 1/2 (g - d2) Y Lambda^-1, with g = diag(Y Y')
Yf    <- mds$Y
lam   <- mds$vaps[seq_len(ncol(Yf))]
gdiag <- rowSums(Yf^2)
ynew  <- 0.5 * sweep(-d2_new, 2, gdiag, "+") %*% Yf[, 1:2]
ynew  <- sweep(ynew, 2, lam[1:2], "/")

# Sanity check: interpolating a unit that is already in the map must return its own coordinates
y1_check <- 0.5 * as.numeric((gdiag - D2[1, ]) %*% Yf[, 1:2]) / lam[1:2]
cat("Check interpolation (should be ~0):", max(abs(y1_check - Yf[1, 1:2])), "\n")

df_inf <- cbind(meta, PCo1 = ynew[, 1], PCo2 = ynew[, 2])
df_inf$variable <- factor(df_inf$variable, levels = names(X))
cloud  <- data.frame(PCo1 = Yf[, 1], PCo2 = Yf[, 2])
df_infq <- df_inf[df_inf$variable %in% names(X)[1:(p1 + p2)], ]   # quantitative + binary: curve
df_infc <- df_inf[df_inf$variable %in% mult, ]                    # multiclass: labelled points

fig$mds_influence <- ggplot() +
  geom_point(data = cloud, aes(PCo1, PCo2), colour = "grey80", size = 0.4, alpha = 0.5) +
  geom_path(data = df_infq, aes(PCo1, PCo2, group = variable), colour = ink, linewidth = 0.6,
            arrow = arrow(length = unit(1.5, "mm"))) +
  geom_point(data = df_infc, aes(PCo1, PCo2), colour = ink, size = 1) +
  ggrepel::geom_text_repel(data = df_infc, aes(PCo1, PCo2, label = valor), colour = ink, size = 2.1, max.overlaps = 20, segment.size = 0.2) +
  facet_wrap(~variable, ncol = 4) +
  labs(x = "PCo1", y = "PCo2", title = "Partial influence of each variable on the MDS map (Gower)")
save_fig(fig$mds_influence, "mds_influence", 9, 9)

# Numerical summary: extension of each curve relative to the spread of the units on each axis
infl_tab <- do.call(rbind, lapply(split(df_inf, df_inf$variable), function(d)
  data.frame(variable = d$variable[1],
             PCo1 = diff(range(d$PCo1)) / diff(range(Yf[, 1])),
             PCo2 = diff(range(d$PCo2)) / diff(range(Yf[, 2])))))
infl_tab$total <- sqrt(infl_tab$PCo1^2 + infl_tab$PCo2^2)
tab$influencia <- infl_tab[order(-infl_tab$total), ]
rownames(tab$influencia) <- NULL
print(transform(tab$influencia, PCo1 = round(PCo1, 2), PCo2 = round(PCo2, 2), total = round(total, 2)))


# 2.4 .- RelMS

stopifnot(p1 + p2 + p3 == ncol(X))
vg <- function(D2) sum(D2) / nrow(D2)^2                  # variabilidad geométrica (como en los apuntes)

# RelMS metric: Mahalanobis for quant, Hamming (matching coefficient) for binary and multiclass
Dquant <- maha2(X[, 1:p1])
Dqual  <- 1 - coincidencias(X[, (p1 + 1):ncol(X)])
Djoint <- relms2(Dquant, Dqual)

# Gower to compare
D2g    <- 2 * (1 - gower2(X, p1, p2, p3))
D2g    <- D2g / vg(D2g)
Djoint <- Djoint / vg(Djoint)
mg <- coorp(D2g)
mr <- coorp(Djoint)

tab$gower_vs_relms <- data.frame(
  metrica   = c("Gower", "RelMS"),
  pct_2ejes = round(c(mg$acum[2], mr$acum[2]), 1),
  ejes_80   = c(which(mg$acum >= 80)[1], which(mr$acum >= 80)[1]))
print(tab$gower_vs_relms)
cat("Correlación entre distancias al cuadrado (Gower, RelMS):",
    round(cor(D2g[lower.tri(D2g)], Djoint[lower.tri(Djoint)]), 3), "\n")

# Align sign of axes and compare
Yg <- mg$Y[, 1:3]; Yr <- mr$Y[, 1:3]
tab$cor_ejes_g_r <- round(cor(Yg, Yr), 2)
print(tab$cor_ejes_g_r)
Yr <- sweep(Yr, 2, sign(diag(cor(Yg, Yr))), "*")

# MDS maps: Gower vs RelMS
df_mdsvsgower <- rbind(data.frame(px = Yg[, 1], py = Yg[, 2], clase = cls, metrica = "Gower"),
            data.frame(px = Yr[, 1], py = Yr[, 2], clase = cls, metrica = "RelMS"))
df_mdsvsgower$metrica <- factor(df_mdsvsgower$metrica, levels = c("Gower", "RelMS"))
fig$mds_gower_relms <- ggplot(df_mdsvsgower, aes(px, py, colour = clase)) +
  geom_point(alpha = .45, size = 1) + sc_risk_col +
  facet_wrap(~metrica) + coord_equal() +
  labs(x = "PCo1", y = "PCo2", title = "MDS with Gower's distance and with RelMS")
save_fig(fig$mds_gower_relms, "mds_gower_relms", 7, 3.6)

# Interpretation of coordinates:
ct_g <- correlaciones2(X, Yg, p1, p2 + p3)
ct_r <- correlaciones2(X, Yr, p1, p2 + p3)
print(round(ct_g, 2))
print(round(ct_r, 2))
corr_long <- function(ct, metrica) data.frame(
  variable = factor(rep(rownames(ct), ncol(ct)), levels = rev(rownames(ct))),
  eje      = rep(colnames(ct), each = nrow(ct)),
  valor    = as.vector(ct), metrica = metrica,
  tipo     = factor(rep(c(rep("Pearson", p1), rep("Cramér's V", p2 + p3)), ncol(ct)),
                    levels = c("Pearson", "Cramér's V")))
df_cor2 <- rbind(corr_long(ct_g, "Gower"), corr_long(ct_r, "RelMS"))
df_cor2$metrica <- factor(df_cor2$metrica, levels = c("Gower", "RelMS"))
fig$mds_corr_relms <- ggplot(df_cor2, aes(eje, variable, fill = valor)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", valor)), size = 2.5, colour = ink) +
  scale_fill_gradient2(low = "#762a83", mid = "#f7f7f7", high = "#1b7837",
                       midpoint = 0, limits = c(-1, 1)) +
  facet_grid(tipo ~ metrica, scales = "free_y", space = "free_y") +
  labs(x = NULL, y = NULL, title = "Association between variables and coordinates: Gower vs RelMS") +
  theme(legend.position = "right", strip.text.y = element_text(angle = 0))
save_fig(fig$mds_corr_relms, "mds_corr_relms", 8, 6)

# 2.5 .- Stability of MDS (Jackknife + Gower interpolation)

sens_gower <- sensitividad_gower(D2, k = 2, level = 0.95, nsub = 250, seed = 2026)

# Same subsample of 250 units used inside sensitividad_gower (seed = 2026)
set.seed(2026)
idx_sub <- sort(sample(nrow(D2), 250))
df_sens <- data.frame(px = sens_gower$Y[, 1], py = sens_gower$Y[, 2],
                      r = sens_gower$radius, clase = cls[idx_sub])

# Points and 95% confidence hyperspheres
theta <- seq(0, 2 * pi, length.out = 60)
circles <- do.call(rbind, lapply(seq_len(nrow(df_sens)), function(i) {
  data.frame(
    id = i,
    x = df_sens$px[i] + df_sens$r[i] * cos(theta),
    y = df_sens$py[i] + df_sens$r[i] * sin(theta),
    clase = df_sens$clase[i]
  )
}))

fig$mds_stab <- ggplot() +
  geom_path(data = circles, aes(x, y, group = id, colour = clase), alpha = 0.25, linewidth = 0.4) +
  geom_point(data = df_sens, aes(px, py, colour = clase), size = 1, alpha = 0.8) +
  sc_risk_col +
  coord_equal() +
  labs(x = "PCo1", y = "PCo2", title = "MDS stability (jackknife and 95% hyperspheres)")
save_fig(fig$mds_stab, "mds_stab", 6.5, 5.5)

res$mean_radius <- round(mean(sens_gower$radius), 4)
cat("Radio medio de las hiperesferas (95%):", res$mean_radius, "\n")


# 2.5b .- Stability: Gower vs RelMS (same jackknife, same 250 units, same scale)
# D2g and Djoint have been standardised to the same geometric variability (=1),
# so the radii of the confidence hyperspheres are directly comparable.
sens_g2 <- sensitividad_gower(D2g,    k = 2, level = 0.95, nsub = 250, seed = 2026)
sens_r2 <- sensitividad_gower(Djoint, k = 2, level = 0.95, nsub = 250, seed = 2026)

rad_stats <- function(r) c(media = mean(r), mediana = median(r), MAD = mad(r),
                           sd = sd(r), maximo = max(r))
tab$radios <- round(rbind(Gower = rad_stats(sens_g2$radius),
                          RelMS = rad_stats(sens_r2$radius)), 4)
print(tab$radios)

df_rad <- rbind(data.frame(radio = sens_g2$radius, metrica = "Gower"),
                data.frame(radio = sens_r2$radius, metrica = "RelMS"))
fig$mds_radios <- ggplot(df_rad, aes(radio, colour = metrica, fill = metrica)) +
  geom_density(alpha = 0.15, linewidth = 0.9) +
  scale_colour_manual(values = c(Gower = col_good, RelMS = "#1b7837")) +
  scale_fill_manual(values = c(Gower = col_good, RelMS = "#1b7837")) +
  labs(x = "Radius of the 95% hypersphere", y = "Density", colour = NULL, fill = NULL,
       title = "MDS stability: Gower vs RelMS")
save_fig(fig$mds_radios, "mds_radios", 6.5, 4)


# 2.6 .- Robustness in RelMS (Classical vs Robust Mahalanobis)

# Orthogonal Procrustes: rotate the contaminated map onto the clean one (fixes signs / rotations)
procrustes_align <- function(Yc, Y0) {
  n <- nrow(Y0)
  A <- scale(Y0, scale = FALSE)
  B <- sweep(Yc, 2, colMeans(Yc[1:n, , drop = FALSE]))
  sv <- svd(crossprod(B[1:n, , drop = FALSE], A))
  list(Y = B %*% (sv$u %*% t(sv$v)),
       corr = sum(sv$d) / sqrt(sum(A^2) * sum(B[1:n, ]^2)))
}

Dquant_rob <- robust2_maha(X[, 1:p1], trim = 0.05)
Djoint_rob <- relms2(Dquant_rob, Dqual)
Djoint_rob <- Djoint_rob / vg(Djoint_rob)          # misma escala que Djoint

mr_rob <- coorp(Djoint_rob)
al_rob <- procrustes_align(mr_rob$Y[, 1:3], Yr)    # alinea el robusto con el clásico
Yr_rob <- al_rob$Y

tab$cor_relms_rob <- round(al_rob$corr, 3)         # correlación de Procrustes (1 = mismo mapa)
print(tab$cor_relms_rob)

df_rob <- rbind(
  data.frame(px = Yr[, 1],     py = Yr[, 2],     clase = cls, metrica = "Classical RelMS"),
  data.frame(px = Yr_rob[, 1], py = Yr_rob[, 2], clase = cls, metrica = "Robust RelMS")
)
df_rob$metrica <- factor(df_rob$metrica, levels = c("Classical RelMS", "Robust RelMS"))

fig$mds_rob <- ggplot(df_rob, aes(px, py, colour = clase)) +
  geom_point(alpha = 0.45, size = 1) +
  sc_risk_col +
  facet_wrap(~metrica) +
  coord_equal() +
  labs(x = "PCo1", y = "PCo2", title = "Robustness of RelMS: classical vs robust Mahalanobis")
save_fig(fig$mds_rob, "mds_rob", 7, 3.6)



# 2.7 .- Robustness: contamination with 5% of outliers (as in the course notes)
# We add outliers to the dataset, recompute Gower / RelMS / robust RelMS and measure how much
# the map of the ORIGINAL units changes (Procrustes correlation, 1 = nothing changes) and how
# isolated the outliers appear on the map (mean distance to the centroid, outliers / originals).

n0    <- nrow(X)
n_out <- round(0.05 * n0)
qv    <- names(X)[1:p1]
mu    <- sapply(X[qv], mean); sdv <- sapply(X[qv], sd)

set.seed(2026)
make_outliers <- function(type) {
  o    <- X[sample(n0, n_out), , drop = FALSE]
  setf <- function(v, lv) factor(rep(lv, n_out), levels = levels(X[[v]]))
  jit  <- function(v, k) unname(mu[v] + k * sdv[v]) + rnorm(n_out, 0, 0.1 * unname(sdv[v]))
  if (type == "C1") {          # extreme quantitative values (very long and very large credits)
    o$`log(Duration)`     <- jit("log(Duration)", 4)
    o$`log(CreditAmount)` <- jit("log(CreditAmount)", 4)
  } else {                     # incoherent profile: very young, >=7 years employed, big credit, rich account
    o$`log(Age)`          <- jit("log(Age)", -3)
    o$`log(CreditAmount)` <- jit("log(CreditAmount)", 3)
    o$Employment      <- setf("Employment", ">=7 yrs")
    o$CheckingAccount <- setf("CheckingAccount", ">=200 DM")
  }
  o
}

dist_metrics <- function(Xc) {
  D2c  <- 2 * (1 - gower2(Xc, p1, p2, p3))
  Dq   <- 1 - coincidencias(Xc[, (p1 + 1):ncol(Xc)])
  Dj   <- relms2(maha2(Xc[, 1:p1]), Dq)
  Djr  <- relms2(robust2_maha(Xc[, 1:p1], trim = 0.05), Dq)
  list(Gower = D2c / vg(D2c), RelMS = Dj / vg(Dj), `Robust RelMS` = Djr / vg(Djr))
}

Y0 <- list(Gower = mg$Y[, 1:3], RelMS = mr$Y[, 1:3], `Robust RelMS` = mr_rob$Y[, 1:3])

res_cont <- list(); df_cont <- list()
for (ct in c("C1", "C2")) {
  Dc <- dist_metrics(rbind(X, make_outliers(ct)))
  for (met in names(Dc)) {
    al  <- procrustes_align(coorp(Dc[[met]])$Y[, 1:3], Y0[[met]])
    cen <- colMeans(al$Y[1:n0, 1:2])
    dd  <- sqrt(rowSums(sweep(al$Y[, 1:2], 2, cen)^2))
    res_cont[[length(res_cont) + 1]] <- data.frame(
      contaminacion = ct, metrica = met,
      corr_procrustes = round(al$corr, 3),
      aislamiento_outliers = round(mean(dd[n0 + 1:n_out]) / mean(dd[1:n0]), 2))
    df_cont[[length(df_cont) + 1]] <- data.frame(
      px = al$Y[, 1], py = al$Y[, 2],
      tipo = rep(c("Original", "Outlier"), c(n0, n_out)),
      contaminacion = ct, metrica = met)
  }
}
tab$contaminacion <- do.call(rbind, res_cont)
print(tab$contaminacion)

df_cont <- do.call(rbind, df_cont)
df_cont$metrica <- factor(df_cont$metrica, levels = c("Gower", "RelMS", "Robust RelMS"))
fig$mds_contam <- ggplot(df_cont, aes(px, py)) +
  geom_point(data = subset(df_cont, tipo == "Original"), colour = "grey70", alpha = 0.4, size = 0.6) +
  geom_point(data = subset(df_cont, tipo == "Outlier"),  colour = "#d62728", size = 1.1) +
  facet_grid(contaminacion ~ metrica) + coord_equal() +
  labs(x = "PCo1", y = "PCo2",
       title = "Contamination with 5% outliers (red): maps aligned with the clean configuration")
save_fig(fig$mds_contam, "mds_contam", 9, 6)


## ---------------------------------------------------------------------
## 3. Distance-Based Predictive Models (DB-GLM)
## ---------------------------------------------------------------------
library(dbstats)

# 3.1 Stratified Train / Test split (75% / 25%)
set.seed(2026)
idx_good <- which(y == 0)
idx_bad  <- which(y == 1)
tr <- sort(c(sample(idx_good, round(0.75 * length(idx_good))),
             sample(idx_bad,  round(0.75 * length(idx_bad)))))
te <- setdiff(seq_len(nrow(X)), tr)

y_tr <- y[tr]; y_te <- y[te]

# Squared distance matrices for train (tr x tr) and test-to-train (te x tr)
D2g_tr <- as_D2(D2g[tr, tr]);       D2g_te <- as_D2(D2g[te, tr])
D2r_tr <- as_D2(Djoint[tr, tr]);    D2r_te <- as_D2(Djoint[te, tr])


# 3.2 DB-GLM for a grid of effective ranks (loaded from .rds, or fitted if missing)
fit_grid <- function(D2_train, ks) lapply(ks, function(k)
  dbglm(D2_train, y_tr, family = binomial(link = "logit"),
        method = "eff.rank", eff.rank = k))
load_or_fit <- function(file, D2_train, ks) {
  if (file.exists(file)) return(readRDS(file))
  fits <- fit_grid(D2_train, ks)
  saveRDS(fits, file)
  fits
}
fits_gower <- load_or_fit("fits_gower.rds", D2g_tr, c(10, 12, 14:19))
fits_relms <- load_or_fit("fits_relms.rds", D2r_tr, c(10, 12:16))

criteria <- function(fits, metric) do.call(rbind, lapply(fits, function(m)
  data.frame(Metric = metric, k = round(m$eff.rank), Deviance = m$deviance,
             AIC = m$aic, BIC = m$bic, GCV = m$gcv)))
tab$dbglm_criterios <- rbind(criteria(fits_gower, "Gower"), criteria(fits_relms, "RelMS"))
print(tab$dbglm_criterios)

# Model selection by GCV (k = 19 for Gower, k = 15 for RelMS)
fit_gower <- fits_gower[[which.min(sapply(fits_gower, function(m) m$gcv))]]
fit_relms <- fits_relms[[which.min(sapply(fits_relms, function(m) m$gcv))]]

cat("Selected Gower: k =", round(fit_gower$eff.rank),
    "| Selected RelMS: k =", round(fit_relms$eff.rank), "\n")


# 3.3 Diagnostic plots of dbglm (native dbstats plots)
png("figures/dbglm_diag_gower.png", width = 2100, height = 1400, res = 300)
par(mfrow = c(2, 2))
plot(fit_gower, which = c(1, 2, 3, 5))
dev.off()

png("figures/dbglm_diag_relms.png", width = 2100, height = 1400, res = 300)
par(mfrow = c(2, 2))
plot(fit_relms, which = c(1, 2, 3, 5))
dev.off()


# 3.4 Out-of-sample prediction (Test) and comparison with classical GLM
# 'df' holds Target as a Good/Bad factor and the same log transformations
df_glm <- df; names(df_glm) <- make.names(names(df_glm))   # log(Age) -> log.Age.
glm_clasico <- glm(Target ~ ., data = df_glm[tr, ], family = binomial(link = "logit"))

p_gower <- as.numeric(predict(fit_gower, newdata = D2g_te, type.pred = "response", type.var = "D2"))
p_relms <- as.numeric(predict(fit_relms, newdata = D2r_te, type.pred = "response", type.var = "D2"))
p_glm   <- as.numeric(predict(glm_clasico, newdata = df_glm[te, ], type = "response"))

calc_auc <- function(y_true, prob) {
  r <- rank(prob)
  n1 <- sum(y_true == 1); n0 <- sum(y_true == 0)
  (sum(r[y_true == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

eval_test <- function(y_true, prob, nombre, corte = 0.5) {
  pred <- ifelse(prob >= corte, 1, 0)
  TP <- sum(pred == 1 & y_true == 1)
  TN <- sum(pred == 0 & y_true == 0)
  FP <- sum(pred == 1 & y_true == 0)
  FN <- sum(pred == 0 & y_true == 1)
  data.frame(
    Modelo        = nombre,
    Accuracy      = round((TP + TN) / length(y_true), 3),
    Sensibilidad  = round(TP / (TP + FN), 3),
    Especificidad = round(TN / (TN + FP), 3),
    AUC           = round(calc_auc(y_true, prob), 3)
  )
}

tab$test_resultados <- rbind(
  eval_test(y_te, p_gower, paste0("DB-GLM Gower (k=", round(fit_gower$eff.rank), ")")),
  eval_test(y_te, p_relms, paste0("DB-GLM RelMS (k=", round(fit_relms$eff.rank), ")")),
  eval_test(y_te, p_glm,   "Classical logistic GLM")
)
saveRDS(tab$test_resultados, "tab_test_resultados.rds")
print(tab$test_resultados)

#===============================================================================
# ---- 1. Functions ----------------------------------------------------
auc_rank   <- function(y, p) {                       # rank-based AUC (Mann-Whitney)
  r <- rank(p); n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
gini_index <- function(y, p) 2 * auc_rank(y, p) - 1  # Gini = 2·AUC - 1

# Sensitivity (TPR) and 1-specificity (FPR) at cut-offs s; "Bad" if p >= s
roc_points <- function(y, p, s) data.frame(
  s   = s,
  TPR = vapply(s, function(t) mean(p[y == 1] >= t), numeric(1)),
  FPR = vapply(s, function(t) mean(p[y == 0] >= t), numeric(1)))

# K-S: maximum difference between the cumulative distributions of the predicted
# probabilities of good and bad risks (max TPR - FPR) and the cut-off s* attaining it
ks_cut <- function(y, p) {
  s <- sort(unique(p)); r <- roc_points(y, p, s); r$ks <- r$TPR - r$FPR
  i <- which.max(r$ks)
  list(s = s[i], ks = r$ks[i], FPR = r$FPR[i], TPR = r$TPR[i])
}

# Performance at cut-off s, using the cost matrix of the dataset: accepting a
# bad applicant (FN) costs c_fn and rejecting a good one (FP) costs c_fp
perf_at <- function(y, p, s, c_fn = 5, c_fp = 1) {
  pred <- as.integer(p >= s)
  TP <- sum(pred == 1 & y == 1); TN <- sum(pred == 0 & y == 0)
  FP <- sum(pred == 1 & y == 0); FN <- sum(pred == 0 & y == 1)
  data.frame(Accuracy = (TP + TN) / length(y), Sensibilidad = TP / (TP + FN),
             Especificidad = TN / (TN + FP), Coste = (c_fn * FN + c_fp * FP) / length(y))
}
# Misclassification probabilities and mean cost per applicant over a grid of cut-offs
curvas_corte <- function(y, p, cuts = seq(0.05, 0.95, by = 0.05), c_fn = 5, c_fp = 1) {
  do.call(rbind, lapply(cuts, function(s) {
    pr <- perf_at(y, p, s, c_fn, c_fp)
    data.frame(s = s, mal_buenos = 1 - pr$Especificidad,  # good classified as bad
               mal_malos = 1 - pr$Sensibilidad,           # bad classified as good
               global = 1 - pr$Accuracy, coste = pr$Coste)
  }))
}
cost_cut <- function(y, p, cuts = seq(0.01, 0.99, by = 0.01), c_fn = 5, c_fp = 1)
  cuts[which.min(curvas_corte(y, p, cuts, c_fn, c_fp)$coste)]

# ---- 2. Predicted probabilities ----------------------------------
modelos_tr <- list("DB-GLM Gower" = as.numeric(fit_gower$fitted.values),
                   "DB-GLM RelMS" = as.numeric(fit_relms$fitted.values),
                   "Classical GLM"  = as.numeric(fitted(glm_clasico)))
modelos_te <- list("DB-GLM Gower" = p_gower, "DB-GLM RelMS" = p_relms, "Classical GLM" = p_glm)
mods <- names(modelos_te)
pal  <- c("DB-GLM Gower" = "#1b7837", "DB-GLM RelMS" = "#eb6834", "Classical GLM" = "#2a78d6")

# ---- 3. K-S, optimal cut-off and Gini (cut-off chosen on TRAINING) -----
ks_tr  <- lapply(modelos_tr, function(p) ks_cut(y_tr, p))
s_cost <- sapply(modelos_tr, function(p) cost_cut(y_tr, p))
tab$corte_ks <- data.frame(
  Modelo     = mods,
  Corte_KS   = round(sapply(ks_tr, function(k) k$s), 3),
  KS         = round(sapply(ks_tr, function(k) k$ks), 3),
  Corte_coste = round(s_cost, 3),
  Gini_train = round(sapply(mods, function(m) gini_index(y_tr, modelos_tr[[m]])), 3),
  Gini_test  = round(sapply(mods, function(m) gini_index(y_te, modelos_te[[m]])), 3),
  row.names  = NULL)
print(tab$corte_ks)
if (!is.null(tab$test_resultados))                    # add Gini to the main table
  tab$test_resultados$Gini <- round(2 * tab$test_resultados$AUC - 1, 3)

# ---- 4. Test sample with three rules: 0.5, K-S and minimum cost -------------
tab$test_cortes <- do.call(rbind, lapply(mods, function(m) {
  reglas <- c("0.5" = 0.5, "K-S" = ks_tr[[m]]$s, "Cost 5:1" = s_cost[[m]])
  do.call(rbind, lapply(names(reglas), function(r)
    cbind(Modelo = m, Regla = r, Corte = round(reglas[[r]], 3),
          round(perf_at(y_te, modelos_te[[m]], reglas[[r]]), 3))))
}))
print(tab$test_cortes)

# ---- 5. Figure A: training ROC curve with the K-S point ------------
df_roc_tr <- do.call(rbind, lapply(mods, function(m) {
  p <- modelos_tr[[m]]
  cbind(Modelo = m, roc_points(y_tr, p, sort(unique(c(0, p, 1)), decreasing = TRUE)))
}))
df_ks <- data.frame(Modelo = mods, s = sapply(ks_tr, function(k) k$s),
                    FPR = sapply(ks_tr, function(k) k$FPR), TPR = sapply(ks_tr, function(k) k$TPR),
                    row.names = NULL)
df_roc_tr$Modelo <- factor(df_roc_tr$Modelo, levels = mods)
df_ks$Modelo     <- factor(df_ks$Modelo, levels = mods)
fig$corte_ks <- ggplot(df_roc_tr, aes(FPR, TPR)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
  geom_line(aes(colour = Modelo), linewidth = .9) +
  geom_segment(data = df_ks, aes(x = FPR, xend = FPR, y = FPR, yend = TPR),
               colour = ink, linetype = 2) +
  geom_point(data = df_ks, aes(FPR, TPR), colour = ink, size = 2) +
  geom_text(data = df_ks, aes(FPR, TPR, label = paste0("s* = ", sprintf("%.2f", s))),
            hjust = -0.15, vjust = 1.4, size = 3, colour = ink) +
  scale_colour_manual(values = pal) + facet_wrap(~Modelo) + coord_equal() +
  guides(colour = "none") +
  labs(x = "1 - Specificity (FPR)", y = "Sensitivity (TPR)",
       title = "ROC curves (training) and K-S cut-off")
save_fig(fig$corte_ks, "corte_ks_roc", 8, 3.6)

# ---- 6. Figure B: misclassification probabilities by cut-off (test) ----
df_mal <- do.call(rbind, lapply(mods, function(m) {
  cc <- curvas_corte(y_te, modelos_te[[m]])
  rbind(data.frame(Modelo = m, s = cc$s, valor = cc$mal_buenos, tipo = "Good applicants rejected"),
        data.frame(Modelo = m, s = cc$s, valor = cc$mal_malos,  tipo = "Bad applicants accepted"),
        data.frame(Modelo = m, s = cc$s, valor = cc$global,     tipo = "Overall"))
}))
df_mal$Modelo <- factor(df_mal$Modelo, levels = mods)
df_mal$tipo   <- factor(df_mal$tipo, levels = c("Good applicants rejected", "Bad applicants accepted", "Overall"))
fig$corte_mal <- ggplot(df_mal, aes(s, valor, colour = tipo)) +
  geom_line(linewidth = .8) +
  geom_vline(data = df_ks, aes(xintercept = s), linetype = 2, colour = ink) +
  scale_colour_manual(values = c(col_good, col_bad, ink)) +
  facet_wrap(~Modelo) +
  labs(x = "Cut-off", y = "Probability of misclassification",
       title = "Misclassification probabilities on the test sample (dashed: K-S cut-off)")
save_fig(fig$corte_mal, "corte_misclass", 8, 3.8)

# ---- 7. Figure C: mean cost per applicant by cut-off (test) ----
df_cost <- do.call(rbind, lapply(mods, function(m)
  cbind(Modelo = m, curvas_corte(y_te, modelos_te[[m]], seq(0.02, 0.98, by = 0.02))[, c("s", "coste")])))
df_cost$Modelo <- factor(df_cost$Modelo, levels = mods)
fig$corte_coste <- ggplot(df_cost, aes(s, coste, colour = Modelo)) +
  geom_vline(xintercept = 1 / 6, linetype = 3, colour = "grey50") +
  geom_line(linewidth = .9) +
  scale_colour_manual(values = pal) +
  labs(x = "Cut-off", y = "Mean cost per applicant (FN = 5, FP = 1)",
       title = "Cost of the error on the test sample (dotted: 1/6)")
save_fig(fig$corte_coste, "corte_coste", 6.5, 4.5)
#===============================================================================

# Test ROC curves
roc_df <- function(y_true, prob, nombre) {
  th <- sort(unique(c(0, prob, 1)), decreasing = TRUE)
  tpr <- sapply(th, function(t) sum(prob >= t & y_true == 1) / sum(y_true == 1))
  fpr <- sapply(th, function(t) sum(prob >= t & y_true == 0) / sum(y_true == 0))
  data.frame(FPR = fpr, TPR = tpr, Modelo = nombre)
}

df_roc <- rbind(
  roc_df(y_te, p_gower, paste0("DB-GLM Gower (AUC=", tab$test_resultados$AUC[1], ")")),
  roc_df(y_te, p_relms, paste0("DB-GLM RelMS (AUC=", tab$test_resultados$AUC[2], ")")),
  roc_df(y_te, p_glm,   paste0("Classical GLM (AUC=",   tab$test_resultados$AUC[3], ")"))
)

fig$roc_test <- ggplot(df_roc, aes(FPR, TPR, colour = Modelo)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
  geom_line(linewidth = 0.9) +
  scale_colour_manual(values = c("#2a78d6", "#1b7837", "#eb6834")) +
  coord_equal() +
  labs(x = "1 - Specificity (FPR)", y = "Sensitivity (TPR)", colour = NULL,
       title = "ROC curves on the test sample")
save_fig(fig$roc_test, "roc_test", 6.5, 5.5)
cat("Done: all figures saved.\n")