# =====================================================================
# Traduccion a R de las funciones Matlab del tema MDS (+ utilidades DB)
# ---------------------------------------------------------------------
# Matlab               ->  R (este archivo)
# gower2.m             ->  gower2()            similitud de Gower (S)
# coorp.m              ->  coorp()             coordenadas principales
# (formula Gower)      ->  interp_gower()      interpolacion de Gower
# coincidencias.m      ->  coincidencias()     similitud por coincidencias
# jaccard.m            ->  jaccard()           similitud de Jaccard
# pdist(.,'mahal').^2  ->  maha2()             Mahalanobis^2
# robust2_maha.m       ->  robust2_maha()      Mahalanobis robusto^2
# relms2.m             ->  relms2()            metrica conjunta RelMS
# correlaciones2.m     ->  correlaciones2()    correlaciones var-coordenadas
# identif_cuantis.m    ->  identif_cuantis()   mapas condicionados (cuanti)
# identif_cualis.m     ->  identif_cualis()    mapas condicionados (cuali)
# influence.m          ->  influence2()        influencia parcial de variables
# sensitividad_Gower.m ->  sensitividad_gower()estabilidad por jackknife
# (bootstrap 9.2)      ->  boot_eigen()        estabilidad por bootstrap
# =====================================================================

# ---- 1. gower2: similitud de Gower ----------------------------------- (usada)
# X: columnas ordenadas como cuantitativas (p1), binarias 0/1 (p2) y
# categoricas multiestado (p3).
# Devuelve S (n x n). Distancia al cuadrado: D2 = 2*(1 - S) (tema MDS).
gower2 <- function(X, p1, p2, p3) {
  X <- as.data.frame(X); n <- nrow(X)
  num <- matrix(0, n, n); den <- matrix(0, n, n)
  for (h in seq_len(p1)) {                       # cuantitativas
    x <- as.numeric(X[[h]]); G <- diff(range(x))
    if (G == 0) next
    num <- num + (1 - abs(outer(x, x, "-")) / G); den <- den + 1
  }
  for (h in p1 + seq_len(p2)) {                  # binarias (asimetricas)
    x <- as.numeric(X[[h]])
    a <- outer(x, x, "*"); d <- outer(1 - x, 1 - x, "*")
    num <- num + a; den <- den + (1 - d)         # den: p2 - d_ij
  }
  for (h in p1 + p2 + seq_len(p3)) {             # categoricas
    x <- as.integer(factor(X[[h]]))
    num <- num + outer(x, x, "=="); den <- den + 1
  }
  S <- num / den; S[den == 0] <- 1
  S
}

# ---- 2. coorp: coordenadas principales (MDS clasico) ------------------
# D2: matriz de distancias AL CUADRADO. Devuelve lista con Y, vaps,
# percent y acum (como [Y,vaps,percent,acum]=coorp(D2)).
coorp <- function(D2, tol = 1e-10) {
  n <- nrow(D2); H <- diag(n) - matrix(1 / n, n, n)
  G <- -0.5 * H %*% D2 %*% H; G <- (G + t(G)) / 2
  e <- eigen(G, symmetric = TRUE)
  vaps <- e$values
  if (any(vaps < -1e-8 * max(abs(vaps))))
    warning("D2 no cumple la propiedad euclidea: hay autovalores negativos")
  pos <- vaps > tol * max(vaps)
  Y <- sweep(e$vectors[, pos, drop = FALSE], 2, sqrt(vaps[pos]), "*")
  vp <- pmax(vaps, 0)
  percent <- 100 * vp / sum(vp)
  list(Y = Y, vaps = vaps, percent = percent, acum = cumsum(percent))
}

# ---- 3. Interpolacion de Gower ----------------------------------------
# Y, vaps: salida de coorp. D2new: vector (longitud n) o matriz k x n con
# las distancias al cuadrado de los k puntos nuevos a las n unidades.
# y_new = 1/2 (g - delta) Y Lambda^{-1}, con g = diag(YY').
interp_gower <- function(Y, vaps, D2new) {
  D2new <- matrix(D2new, ncol = nrow(Y))
  g <- rowSums(Y^2)
  0.5 * (matrix(g, nrow(D2new), length(g), byrow = TRUE) - D2new) %*% Y %*%
    diag(1 / vaps[seq_len(ncol(Y))], ncol(Y))
}

# ---- 4. Similitudes para RelMS ----------------------------------------
coincidencias <- function(X) {                   # proporcion de coincidencias
  X <- as.data.frame(X); n <- nrow(X); S <- matrix(0, n, n)
  for (h in seq_along(X)) { x <- as.integer(factor(X[[h]])); S <- S + outer(x, x, "==") }
  S / ncol(X)
}
jaccard <- function(X) {                         # X binaria 0/1
  X <- as.matrix(X)
  a <- X %*% t(X); b <- X %*% t(1 - X); c <- (1 - X) %*% t(X)
  S <- a / (a + b + c); S[is.nan(S)] <- 1; S
}
maha2 <- function(X, S = cov(X)) {               # Mahalanobis^2 entre unidades
  X <- as.matrix(X); R <- chol(solve(S))
  as.matrix(dist(X %*% t(R)))^2
}
# Mahalanobis robusto^2: varianzas recortadas (5%) y covarianzas de
# Gnanadesikan s*_jk = (var*(Xj+Xk) - var*(Xj-Xk))/4.
# [SUPUESTO] el recorte se aplica a cada cola. Alternativa: paquete
# dbrobust (R).
robust2_maha <- function(X, trim = 0.05) {
  X <- as.matrix(X); p <- ncol(X)
  tv <- function(v) { q <- quantile(v, c(trim, 1 - trim)); var(v[v >= q[1] & v <= q[2]]) }
  S <- matrix(0, p, p)
  for (j in 1:p) for (k in 1:p)
    S[j, k] <- if (j == k) tv(X[, j]) else (tv(X[, j] + X[, k]) - tv(X[, j] - X[, k])) / 4
  e <- eigen((S + t(S)) / 2, symmetric = TRUE)   # forzar S definida positiva
  S <- e$vectors %*% diag(pmax(e$values, 1e-8 * max(e$values)), p) %*% t(e$vectors)
  maha2(X, S)
}

# ---- 5. relms2: metrica conjunta RelMS --------------------------------
# Entradas: matrices de distancias AL CUADRADO, una por tipo de variable
# (p.ej. relms2(Dquant, Dqual)). Devuelve la matriz conjunta de
# distancias al cuadrado (usable en coorp).
# Pasos (diapositivas): 1) igualar variabilidad geometrica
# V_k = 1'D_k1/(2n^2), D_k <- D_k/V_k; 2) G_k = -1/2 H D_k H;
# 3) G = sum G_k - (1/p) sum_{k!=l} G_k^{1/2} G_l^{1/2}.
# [SUPUESTO] la diapositiva muestra p=3 bloques con factor 1/3; aqui se
# generaliza a 1/p (con bloques identicos devuelve ese mismo bloque).
relms2 <- function(...) {
  Ds <- list(...); n <- nrow(Ds[[1]]); p <- length(Ds)
  H <- diag(n) - matrix(1 / n, n, n)
  Gs <- lapply(Ds, function(D) { V <- sum(D) / (2 * n^2); -0.5 * H %*% (D / V) %*% H })
  rt <- lapply(Gs, function(G) {
    e <- eigen((G + t(G)) / 2, symmetric = TRUE)
    e$vectors %*% diag(sqrt(pmax(e$values, 0)), n) %*% t(e$vectors) })
  G <- Reduce("+", Gs)
  for (k in 1:p) for (l in 1:p) if (k != l) G <- G - (1 / p) * rt[[k]] %*% rt[[l]]
  G <- (G + t(G)) / 2; d <- diag(G)
  outer(d, d, "+") - 2 * G
}

# ---- 6. Interpretacion de las coordenadas -----------------------------
cramer_v <- function(a, b) {
  t <- table(a, b)
  chi <- suppressWarnings(chisq.test(t, correct = FALSE)$statistic)
  as.numeric(sqrt(chi / (sum(t) * (min(dim(t)) - 1))))
}
# X: columnas ordenadas cuantitativas (pcuant), nominales (pnominal) y
# ordinales (resto). Pearson / V de Cramer / Spearman.
# [SUPUESTO] para V de Cramer se discretiza la coordenada en 'nbins'
# cuantiles. Las ordinales deben estar codificadas en su orden natural.
correlaciones2 <- function(X, Y, pcuant, pnominal, nbins = 5) {
  X <- as.data.frame(X); p <- ncol(X); k <- ncol(Y)
  out <- matrix(NA_real_, p, k, dimnames = list(names(X), paste0("PCo", 1:k)))
  for (j in 1:p) for (m in 1:k) {
    out[j, m] <- if (j <= pcuant) cor(as.numeric(X[[j]]), Y[, m])
    else if (j <= pcuant + pnominal)
      cramer_v(X[[j]], ceiling(nbins * rank(Y[, m], ties.method = "first") / nrow(Y)))
    else cor(as.numeric(X[[j]]), Y[, m], method = "spearman")
  }
  out
}
heatmap_corr <- function(tab) {                  # mapa de calor de correlaciones2
  op <- par(mar = c(4, 9, 2, 1)); on.exit(par(op))
  image(t(tab[nrow(tab):1, , drop = FALSE]), axes = FALSE,
        col = hcl.colors(21, "RdBu"), zlim = c(-1, 1))
  axis(1, seq(0, 1, length.out = ncol(tab)), colnames(tab))
  axis(2, seq(0, 1, length.out = nrow(tab)), rev(rownames(tab)), las = 1, cex.axis = 0.7)
}
identif_cuantis <- function(Xq, Y, nbins = 3) {  # mapas condicionados (cuantitativas)
  Xq <- as.data.frame(Xq); cols <- hcl.colors(nbins, "Zissou 1")
  op <- par(mfrow = n2mfrow(ncol(Xq)), mar = c(4, 4, 2, 1)); on.exit(par(op))
  for (h in seq_along(Xq)) {
    x <- as.numeric(Xq[[h]])
    g <- ceiling(nbins * rank(x, ties.method = "first") / length(x))  # tramos por rangos (admite empates)
    plot(Y[, 1], Y[, 2], col = cols[g], pch = 19, cex = 0.6, main = names(Xq)[h], xlab = "PCo1", ylab = "PCo2")
  }
}
identif_cualis <- function(Xc, Y) {              # mapas condicionados (categoricas)
  Xc <- as.data.frame(Xc)
  op <- par(mfrow = n2mfrow(ncol(Xc)), mar = c(4, 4, 2, 1)); on.exit(par(op))
  for (h in seq_along(Xc)) {
    f <- factor(Xc[[h]]); cols <- hcl.colors(nlevels(f), "Dark 3")
    plot(Y[, 1], Y[, 2], col = cols[f], pch = 19, cex = 0.6, main = names(Xc)[h], xlab = "PCo1", ylab = "PCo2")
    legend("topright", levels(f), col = cols, pch = 19, cex = 0.6, bty = "n")
  }
}

# ---- 7. Influencia parcial de las variables (biplot no lineal) --------
# [SUPUESTO] unidad virtual que solo aporta informacion en la variable
# h: su similitud de Gower con cada unidad es la similitud parcial en h
# (cuantitativa: 1-|x-t|/rango; categorica: coincidencia con la categoria).
# 'fac' debe coincidir con el usado en D2 = fac*(1-S) al calcular Y (tema MDS: 2).
influence2 <- function(X, p1, Y, vaps, fac = 2, axes = c(1, 2), npts = 40, plot = TRUE) {
  X <- as.data.frame(X); out <- list()
  for (h in seq_along(X)) {
    x <- X[[h]]
    if (h <= p1) {
      x <- as.numeric(x); t <- seq(min(x), max(x), length.out = npts)
      S <- 1 - abs(outer(t, x, "-")) / diff(range(x)); lab <- signif(t, 3)
    } else {
      f <- factor(x); lab <- levels(f)
      S <- t(sapply(lab, function(l) as.numeric(f == l)))
    }
    P <- interp_gower(Y, vaps, fac * (1 - S))[, axes, drop = FALSE]
    rownames(P) <- lab; out[[names(X)[h]]] <- P
  }
  if (plot) {
    op <- par(mfrow = n2mfrow(length(out)), mar = c(3, 3, 2, 1)); on.exit(par(op))
    for (h in seq_along(out)) {
      plot(Y[, axes[1]], Y[, axes[2]], col = "grey80", pch = 19, cex = 0.4, main = names(out)[h], xlab = "", ylab = "")
      P <- out[[h]]
      if (h <= p1) { lines(P, col = "red", lwd = 2); points(P[c(1, nrow(P)), , drop = FALSE], pch = 19, col = "red") }
      else { points(P, pch = 19, col = "blue"); text(P, rownames(P), pos = 3, cex = 0.6, col = "blue") }
    }
  }
  invisible(out)
}

# ---- 8. Estabilidad (jackknife + interpolacion de Gower) --------------
# D2: distancias al cuadrado. Para cada unidad i: MDS sin i, y proyeccion
# de i por interpolacion. Radio de la hiperesfera = cuantil 'level' de las
# distancias entre cada punto y sus remuestras (Krzanowski). Alineacion
# solo por signo de los ejes. 'nsub': submuestra (coste ~ n eigen de n x n).
sensitividad_gower <- function(D2, k = 2, level = 0.95, nsub = NULL, seed = 1) {
  if (!is.null(nsub)) { set.seed(seed); idx <- sort(sample(nrow(D2), nsub)); D2 <- D2[idx, idx] }
  n <- nrow(D2); Y <- coorp(D2)$Y[, 1:k, drop = FALSE]
  R <- array(NA_real_, c(n, n, k))                # R[j,i,]: punto j al excluir i
  for (i in 1:n) {
    m <- coorp(D2[-i, -i])
    Yaug <- rbind(m$Y[, 1:k, drop = FALSE], interp_gower(m$Y, m$vaps, D2[i, -i])[, 1:k, drop = FALSE])
    Yaug <- Yaug[order(c(seq_len(n)[-i], i)), , drop = FALSE]
    s <- sign(colSums(Yaug * Y)); s[s == 0] <- 1
    R[, i, ] <- sweep(Yaug, 2, s, "*")
  }
  radius <- sapply(1:n, function(j)
    quantile(sqrt(rowSums(sweep(matrix(R[j, , ], n, k), 2, Y[j, ])^2)), level))
  list(Y = Y, radius = radius, R = R)
}
plot_sensitividad <- function(res, col = "black") {   # puntos + hiperesferas
  Y <- res$Y
  symbols(Y[, 1], Y[, 2], circles = res$radius, inches = FALSE, fg = adjustcolor(col, 0.5),
          xlab = "PCo1", ylab = "PCo2", asp = 1)
  points(Y[, 1], Y[, 2], pch = 19, cex = 0.4, col = col)
}
# Estabilidad por bootstrap (Linting et al. 2007): % de variabilidad de
# las k primeras coordenadas en B remuestras de las unidades.
boot_eigen <- function(D2, B = 200, k = 10, seed = 1) {
  set.seed(seed); n <- nrow(D2)
  t(replicate(B, { i <- sample(n, n, TRUE); coorp(D2[i, i])$percent[1:k] }))
}

# ---- 9. Utilidades DB-models ------------------------------------------
# dbstats usa matrices de distancias al cuadrado con clase "D2" (patron de
# las diapositivas: class(D2_train) <- "D2"; predict(fit, D2[te,tr], type.var="D2")).
as_D2 <- function(M) { class(M) <- "D2"; M }
# Alternativa manual (sin dbstats): GLM sobre las k primeras coordenadas
# principales; los nuevos casos se proyectan con interpolacion de Gower.
# Es equivalente en espiritu a dbglm, pero NO identica (no usa su IRLS ni
# su seleccion de rango efectivo): usadla como comprobacion.
dbglm_manual <- function(D2, y, k, family = binomial()) {
  m <- coorp(D2); Yk <- m$Y[, 1:k, drop = FALSE]; colnames(Yk) <- paste0("PCo", 1:k)
  list(fit = glm(y ~ ., data = data.frame(y = y, Yk), family = family), m = m, k = k)
}
predict_dbglm_manual <- function(obj, D2new, type = "response") {
  Yn <- interp_gower(obj$m$Y, obj$m$vaps, D2new)[, 1:obj$k, drop = FALSE]
  colnames(Yn) <- paste0("PCo", 1:obj$k)
  predict(obj$fit, as.data.frame(Yn), type = type)
}
