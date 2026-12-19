# Temporal coefficient of variation (CV) and fraction of zeros: observed, and predicted by the fitted effective dynamics
# Inputs (from the repository root):
#   output/cores.csv                          core of each dataset (analyses/core_limits.py)
#   output/inference/moments_<f>.csv          estimator for every S (analyses/get_moments_loop.R)
#   output/inference/replicates_<f>.csv.gz    joint bootstrap replicates (b0, b1, b2, c0, c1) per S (the first 1000 used)
#   data/processed/<f>.RData                  abundances
# Outputs in output/coefficient_variation/:
#   cv_observed_per_S.csv   observed median CV and fraction of zeros for each S of the core
#   cv_draws.csv.gz         one row per draw with random replicates (parameters, observed and predicted values)
#   cv_summary.csv          central values and 68 % intervals per dataset (Fig. 3b)
#
# Run from the repository root:  Rscript analyses/coefficient_variation.R

N_DRAWS <- 400
DT_MAX  <- 0.02
P_INF <- 15.87; P_SUP <- 84.13      # 68 % interval
set.seed(20261205)

DATASETS <- data.frame(
  file  = c("bci", "LZ_zoo", "Muggelsee_zoo", "Muggelsee_phyto",
            "ecnasap", "portal_rodents", "women_gut", "WVirginia"),
  label = c("BCI", "LZ", "LMz", "LMp", "ECNASAP", "PP", "WG", "NABBS"),
  stringsAsFactors = FALSE)

in_dir  <- "output/inference"
out_dir <- "output/coefficient_variation"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
cores <- read.csv("output/cores.csv", stringsAsFactors = FALSE)

# ------------------------------------------------------------------ functions
# Parameters of the effective process (r = 1) from the coefficients (c0, c1 not normalised) or from mu, s, q
derived <- function(mu, s, q, rdt, K, b1_negative = TRUE) {
  y2 <- q * (1 - s) / (1 - mu)
  stat <- b1_negative & mu < 1 & s < 1 & K > 0
  stat[is.na(stat)] <- FALSE
  dom <- stat & !is.na(y2) & y2 < 2
  M <- ifelse(stat, (1 - s) / (1 - mu), NA)
  Sig <- ifelse(dom, 2 * (M + s) / (2 / M - q), NA)
  theta <- s + 0.5 * q * Sig
  alpha <- ifelse(dom, M / theta, 0)
  list(rdt = rdt, K = K, M = M, theta = theta, alpha = alpha, domain = dom)
}
parameters <- function(b0, b1, b2, c0, c1) {
  derived(b2 / abs(b1), c0 / (c0 + 2 * b0), c1 * (b0 + c0 / 2) / b1^2, b0 + c0 / 2,
          (b0 + c0 / 2) / abs(b1), b1 < 0 & b0 > 0)
}

pct <- function(v, p) { v <- v[is.finite(v)]; if (length(v)) unname(quantile(v, p / 100)) else rep(NA, length(p)) }

weighted_percentiles <- function(v, w, qs) {
  o <- order(v, method = "radix"); v <- v[o]; w <- w[o]
  F <- (cumsum(w) - w) / (sum(w) - w[length(w)])
  approx(F, v, xout = qs / 100, rule = 2, ties = "ordered")$y
}
anchored_interval <- function(v, m) {     # 68 % interval anchored at m (equal weights)
  v <- v[is.finite(v)]
  if (length(v) < 2 || !is.finite(m)) return(c(NA, NA))
  cc <- (P_SUP - P_INF) / 100
  u <- (sum(v < m) + 0.5 * sum(v == m)) / length(v)
  weighted_percentiles(v, rep(1, length(v)), c(100 * (1 - cc) * u, 100 * (u + cc * (1 - u))))
}

# Observed CV of the first S species: sd/mean with the zeros and without the NA
cv_observed <- function(A, S) {
  apply(A[, 1:S, drop = FALSE], 2, function(x) {
    x <- x[!is.na(x)]
    if (length(x) < 2 || mean(x) <= 0) NA else sd(x) / mean(x)
  })
}

# Simulated series of T censuses for each draw (rows) and Smax species (columns). Returns the median CV of the
# detected species, the fraction of zeros and the fraction of species never detected of each draw.
simulate <- function(T, S_b, rdt, M, th, al, d, na, dt_max) {
  n <- length(S_b); Smax <- ncol(na)
  active <- outer(S_b, seq_len(Smax), ">=")
  nsub <- ceiling(max(rdt) / dt_max); dt <- rdt / nsub
  rowv <- function(v) matrix(v, n, Smax)
  Mm <- rowv(M); sq <- rowv(sqrt(2 * th * dt)); dtm <- rowv(dt); dm <- rowv(d)
  # stationary start: Gamma(al, th) sampled as Gamma(al + 1, th) * U^(1/al)
  u <- log(matrix(rgamma(n * Smax, shape = rep(al + 1, Smax), scale = rep(th, Smax)), n, Smax)) +
       log(matrix(runif(n * Smax), n, Smax)) / rowv(al)
  s1 <- s2 <- nn <- nz <- matrix(0, n, Smax); det <- matrix(FALSE, n, Smax)
  for (t in seq_len(T)) {
    x <- exp(u); ob <- ifelse(x >= dm, x, 0)
    val <- active & matrix(!na[t, ], n, Smax, byrow = TRUE)
    s1 <- s1 + ifelse(val, ob, 0); s2 <- s2 + ifelse(val, ob * ob, 0); nn <- nn + val
    nz <- nz + (val & ob == 0); det <- det | (val & ob > 0)
    if (t < T) for (k in seq_len(nsub)) u <- u + (Mm - exp(u)) * dtm + sq * rnorm(n * Smax)
  }
  mean_ <- s1 / nn
  cv <- sqrt(pmax(s2 - nn * mean_^2, 0) / (nn - 1)) / mean_
  cv[!(det & active & nn > 1)] <- NA
  list(cv = apply(cv, 1, function(v) if (all(is.na(v))) NA else median(v, na.rm = TRUE)),
       zeros = rowSums(nz) / rowSums(nn),
       never = rowSums(!det & active) / S_b)
}

# ------------------------------------------------------------------ per dataset
per_S <- list(); draws <- list(); summary_ <- list()
for (j in seq_len(nrow(DATASETS))) {
  f <- DATASETS$file[j]; k <- DATASETS$label[j]
  cr <- cores[cores$dataset == f, ]
  if (nrow(cr) != 1) stop("no core for ", f, " in output/cores.csv")
  Ss <- cr$S_lo:cr$S_hi

  load(file.path("data/processed", paste0(f, ".RData")))          # object 'data'; NA kept
  A <- as.matrix(data)
  A <- A[, order(colSums(A, na.rm = TRUE), decreasing = TRUE), drop = FALSE]
  least <- min(A[!is.na(A) & A > 0])                             # detection limit of the dataset
  T <- nrow(A)
  na <- is.na(A[, 1:max(Ss), drop = FALSE])

  # observed, for each S of the core
  cv_obs <- sapply(Ss, function(S) median(cv_observed(A, S), na.rm = TRUE))
  z_obs <- sapply(Ss, function(S) sum(A[, 1:S] == 0, na.rm = TRUE) / sum(!is.na(A[, 1:S])))
  per_S[[k]] <- data.frame(dataset = k, S = Ss, cv_obs = cv_obs, zeros_obs = z_obs)

  m <- read.csv(file.path(in_dir, paste0("moments_", f, ".csv")), check.names = FALSE)
  m$S <- seq_len(nrow(m)) + 2
  R <- read.csv(gzfile(file.path(in_dir, paste0("replicates_", f, ".csv.gz"))))
  R <- R[R$S %in% Ss & R$rep <= 1000, ]                # the first 1000 replicates of each S (ECNASAP and WG keep
                                                       # 10^4 in the core, analyses/extra_replicates.R)

  # draws with random replicates (intervals)
  S_b <- Ss[sample.int(length(Ss), N_DRAWS, replace = TRUE)]
  rows <- t(sapply(S_b, function(S) { idx <- which(R$S == S); idx[sample.int(length(idx), 1)] }))
  C <- R[rows, ]
  b1c <- abs(m$beta1[match(C$S, m$S)])                           # c0, c1 back to non-normalised units
  p <- parameters(C$b0, C$b1, C$b2, C$c0 * b1c, C$c1 * b1c)
  ok <- p$domain; d <- least / p$K
  cvp <- zp <- never <- zt <- rep(NA_real_, N_DRAWS)
  if (any(ok)) {
    sim <- simulate(T, S_b[ok], p$rdt[ok], p$M[ok], p$theta[ok], p$alpha[ok], d[ok], na, DT_MAX)
    cvp[ok] <- sim$cv; zp[ok] <- sim$zeros; never[ok] <- sim$never
    zt[ok] <- pgamma(d[ok], shape = p$alpha[ok], scale = p$theta[ok])
  }
  draws[[k]] <- data.frame(dataset = k, S = S_b, replicate = C$rep, domain = ok, alpha = p$alpha, rdt = p$rdt,
                           M = p$M, theta = p$theta, detection_limit = d,
                           cv_obs = cv_obs[match(S_b, Ss)], cv_pred = cvp,
                           zeros_obs = z_obs[match(S_b, Ss)], zeros_sim = zp, zeros_model = zt,
                           never_detected = never)

  # central value: the model with the estimated parameters (bootstrap means of the coefficients)
  S_p <- Ss[sample.int(length(Ss), N_DRAWS, replace = TRUE)]
  i_p <- match(S_p, m$S)
  K <- m$r[i_p]
  P <- derived(m$mu[i_p], m[["sigma_env2/r"]][i_p], m$sigma_int2[i_p], K * abs(m$beta1[i_p]), K, m$beta1[i_p] < 0)
  okp <- P$domain; dp <- least / P$K
  cv_c <- z_c <- nu_c <- zt_c <- rep(NA_real_, N_DRAWS)
  if (any(okp)) {
    sim <- simulate(T, S_p[okp], P$rdt[okp], P$M[okp], P$theta[okp], P$alpha[okp], dp[okp], na, DT_MAX)
    cv_c[okp] <- sim$cv; z_c[okp] <- sim$zeros; nu_c[okp] <- sim$never
    zt_c[okp] <- pgamma(dp[okp], shape = P$alpha[okp], scale = P$theta[okp])
  }
  mf <- function(v) mean(v[is.finite(v)])

  r <- list(dataset = k, S_lo = min(Ss), S_hi = max(Ss), draws = N_DRAWS, out_of_domain = 1 - mean(ok))
  ob <- pct(cv_obs, c(50, P_INF, P_SUP)); r[c("cv_obs", "cv_obs_inf", "cv_obs_sup")] <- as.list(ob)
  zo <- pct(z_obs, c(50, P_INF, P_SUP)); r[c("zeros_obs", "zeros_obs_inf", "zeros_obs_sup")] <- as.list(zo)
  for (cw in list(list("cv_pred", cvp, cv_c), list("zeros_sim", zp, z_c), list("zeros_model", zt, zt_c),
                  list("never_detected", never, nu_c))) {
    nm <- cw[[1]]; v <- cw[[2]]; central <- mf(cw[[3]])
    q <- pct(v, c(50, P_INF, P_SUP)); an <- anchored_interval(v, central)
    r[[nm]] <- central
    r[[paste0(nm, "_inf")]] <- q[2]; r[[paste0(nm, "_sup")]] <- q[3]
    r[[paste0(nm, "_inf_anchored")]] <- an[1]; r[[paste0(nm, "_sup_anchored")]] <- an[2]
    r[[paste0(nm, "_median_replicates")]] <- q[1]
  }
  summary_[[k]] <- as.data.frame(r, stringsAsFactors = FALSE)
  cat(sprintf("%-8s core %3d-%-3d T=%3d | CV obs %.2f [%.2f, %.2f]  pred %.2f [%.2f, %.2f]  pred/obs %.2f | zeros obs %.2f  model %.2f [%.2f, %.2f]  sim %.2f | never detected %.2f | out of domain %.1f%%\n",
              k, min(Ss), max(Ss), T, r$cv_obs, r$cv_obs_inf, r$cv_obs_sup, r$cv_pred, r$cv_pred_inf_anchored,
              r$cv_pred_sup_anchored, r$cv_pred / r$cv_obs, r$zeros_obs, r$zeros_model, r$zeros_model_inf,
              r$zeros_model_sup, r$zeros_sim, r$never_detected, 100 * r$out_of_domain))
}

fmt <- function(df) {
  for (cname in names(df)) if (is.double(df[[cname]]))
    df[[cname]] <- ifelse(is.na(df[[cname]]), "nan", sprintf("%.6g", df[[cname]]))
  df
}
write.csv(fmt(do.call(rbind, per_S)), file.path(out_dir, "cv_observed_per_S.csv"), row.names = FALSE)
con <- gzfile(file.path(out_dir, "cv_draws.csv.gz"), "w")
write.csv(fmt(do.call(rbind, draws)), con, row.names = FALSE); close(con)
write.csv(fmt(do.call(rbind, summary_)), file.path(out_dir, "cv_summary.csv"), row.names = FALSE)
cat("->", out_dir, "\n")
