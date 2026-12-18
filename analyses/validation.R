# Validation with synthetic communities
# Input: simulations/output_simulations/validation/ (simulations/validation_design.py): points.csv with the true
# values of each point (DMFT, S -> infinity) and, for each point, 100 communities of S = 200 species and T = 200
# censuses (environmental transect: y2 = 0.05, y1 = 0.30, 0.95, 1.6, 5, 10; interaction transect: y1 = 0.05,
# y2 = 0.425, 0.95, 1.21, 1.35; mu = -10).

# Run from the repository root:  Rscript analyses/validation.R [number of cores]

suppressMessages(library(matrixStats))
source("R/gLV_moments.R")

SIM_DIR <- "simulations/output_simulations/validation"
OUT_DIR <- "output/validation"
B1 <- 1000; B2 <- 1000
T_SHORT <- 15; DETECTION <- 1e-3; SEED <- 20261208
P_INF <- 15.87; P_SUP <- 84.13
args <- commandArgs(trailingOnly = TRUE)
N_CORES <- if (length(args)) as.integer(args[1]) else 1
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

points <- read.csv(file.path(SIM_DIR, "points.csv"), stringsAsFactors = FALSE)
S_SIM <- points$S[1]; MU <- points$mu[1]

# ------------------------------------------------------------------ functions
derived <- function(mu, s, q, b1_negative = TRUE, b0_positive = TRUE) {
  y1 <- s * (1 - mu) / (1 - s)
  y2 <- q * (1 - s) / (1 - mu)
  stat <- b1_negative & b0_positive & mu < 1 & s < 1
  stat[is.na(stat)] <- FALSE
  dom <- stat & !is.na(y2) & y2 < 2
  list(y1 = y1, y2 = y2, alpha = ifelse(dom, (2 - y2) / (2 * y1 + y2), 0), stat = stat, domain = dom)
}

band_edges <- function(S) {
  pF <- function(al) pgamma(al / S, al, lower.tail = FALSE)^S
  c(uniroot(function(al) pF(al) - 1 / S, c(1e-4, 1), tol = 1e-12)$root,
    uniroot(function(al) pF(al) - exp(-1 / log(S)), c(1, 50), tol = 1e-12)$root)
}
BAND <- band_edges(S_SIM)
phase <- function(al) if (al > BAND[2]) "SC" else if (al < BAND[1]) "QE" else "band"

weighted_percentiles <- function(v, w, qs) {
  o <- order(v, method = "radix"); v <- v[o]; w <- w[o]
  F <- (cumsum(w) - w) / (sum(w) - w[length(w)])
  approx(F, v, xout = qs / 100, rule = 2, ties = "ordered")$y
}
anchored_interval <- function(v, m) {
  v <- v[is.finite(v)]
  if (length(v) < 2 || !is.finite(m)) return(c(NA, NA))
  cc <- (P_SUP - P_INF) / 100
  u <- (sum(v < m) + 0.5 * sum(v == m)) / length(v)
  weighted_percentiles(v, rep(1, length(v)), c(100 * (1 - cc) * u, 100 * (u + cc * (1 - u))))
}

# Effective (y1, y2) for finite S (exclusion of the own species): mu/kappa and q (1 - 1/S)/kappa^2
effective_S <- function(y1, y2) {
  k <- 1 + MU / S_SIM
  c(y1 * (1 - MU / k) / (1 - MU), y2 * (1 - 1 / S_SIM) * (1 - MU) / (k * k * (1 - MU / k)))
}

# Estimate one series X (censuses x species) with detection limit thr. NULL if there are not enough data.
estimate <- function(X, thr) {
  z <- X < thr
  if (all(z)) return(NULL)
  keep <- !z[-nrow(X), , drop = FALSE] & !z[-1, , drop = FALSE]
  if (sum(keep) < 10 || sum(rowSums(keep) >= 2) < 3) return(NULL)
  D <- X; D[z] <- 0
  m <- gLV_moments(D, ranks = ncol(D), off = min(X[!z]) / 10, B1 = B1, B2 = B2, n_keep = B2)
  b1 <- m$beta1; K <- m$r
  cen <- derived(m$mu, m[["sigma_env2/r"]], m$sigma_int2, b1 < 0, K > 0)
  R <- attr(m, "replicates")
  b1a <- abs(b1)
  c0 <- R$c0 * b1a; c1 <- R$c1 * b1a                       # back to non-normalised units
  J <- derived(R$b2 / abs(R$b1), c0 / (c0 + 2 * R$b0), c1 * (R$b0 + c0 / 2) / R$b1^2, R$b1 < 0, R$b0 > 0)
  out <- list(mu = m$mu, s = m[["sigma_env2/r"]], q = m$sigma_int2, rdt = K * b1a, K = K,
              y1 = cen$y1, y2 = cen$y2, alpha = cen$alpha, domain = cen$domain,
              fraction_zeros = mean(z), rho1 = m$rho1, MWSS = m$MWSS)
  for (cname in c("y1", "y2", "alpha")) {
    sel <- if (cname == "alpha") rep(TRUE, nrow(R)) else J$stat
    v <- J[[cname]][sel]
    ic <- if (sum(sel) > 1) anchored_interval(v, cen[[cname]]) else c(NA, NA)
    out[[paste0("ic_", cname)]] <- cen[[cname]]
    out[[paste0("ic_", cname, "_inf")]] <- ic[1]; out[[paste0("ic_", cname, "_sup")]] <- ic[2]
  }
  out
}

analyse_community <- function(file, P, i) {
  X <- as.matrix(read.table(gzfile(file)))[, -1, drop = FALSE]   # drop the time column
  base <- list(point = P$point, transect = P$transect, y1_true = P$y1, y2_true = P$y2, alpha_true = P$alpha,
               community = i, rdt = P$census_interval)
  if (!all(is.finite(X)) || any(X <= 0)) return(list(c(base, series = "divergent")))
  Mb <- mean(X); Sb <- mean(X^2)
  rows <- list()
  for (series in c("long", "short")) {
    Xs <- if (series == "long") X else X[1:T_SHORT, , drop = FALSE]
    e <- tryCatch(estimate(Xs, DETECTION * P$M), error = function(err) NULL)
    if (is.null(e)) { rows[[series]] <- c(base, series = series, estimable = 0); next }
    rows[[series]] <- c(base, series = series, estimable = 1, alpha_moments = Mb * Mb / (Sb - Mb * Mb),
                        phase = if (e$domain) phase(e$alpha) else "no stationary state", e)
  }
  rows
}

# ------------------------------------------------------------------ run
RNGkind("L'Ecuyer-CMRG")
log_con <- file(file.path(OUT_DIR, "validation.log"), "w")
all_rows <- list(); summary_rows <- list()
for (ip in seq_len(nrow(points))) {
  P <- points[ip, ]
  files <- file.path(SIM_DIR, P$folder, sprintf("Sim_%d_Temp_%.2f_mu_%.2f_sigma_%.2f_N_%d_extra_0.txt.gz",
                     seq_len(P$communities) - 1, P$sigma2_env, P$mu, sqrt(P$sigma2_int), P$S))
  set.seed(SEED + P$point)
  t0 <- Sys.time()
  res <- parallel::mclapply(seq_along(files), function(i) analyse_community(files[i], P, i - 1),
                            mc.cores = N_CORES, mc.set.seed = TRUE)
  rows <- unlist(res, recursive = FALSE)
  all_rows <- c(all_rows, rows)
  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  n_div <- sum(sapply(rows, function(r) r$series == "divergent"))
  e1e2 <- effective_S(P$y1, P$y2)
  for (series in c("long", "short")) {
    F <- Filter(function(r) r$series == series && r$estimable == 1, rows)
    g <- function(cname) sapply(F, function(r) r[[cname]])
    q <- function(v, p) if (length(v)) unname(quantile(v, p / 100)) else NA
    Y1 <- g("y1"); Y2 <- g("y2"); AL <- g("alpha"); ph <- g("phase")
    r <- list(point = P$point, transect = P$transect, series = series,
              T = if (series == "long") P$censuses else T_SHORT,
              y1_true = P$y1, y2_true = P$y2, alpha_true = P$alpha, phase_true = phase(P$alpha),
              sigma2_env = P$sigma2_env, sigma2_int = P$sigma2_int, M = P$M, rdt = P$census_interval,
              n_estimated = length(F), n_divergent = n_div,
              y1_median = q(Y1, 50), y1_p16 = q(Y1, P_INF), y1_p84 = q(Y1, P_SUP),
              y2_median = q(Y2, 50), y2_p16 = q(Y2, P_INF), y2_p84 = q(Y2, P_SUP),
              alpha_median = q(AL, 50), alpha_p16 = q(AL, P_INF), alpha_p84 = q(AL, P_SUP),
              alpha_moments_median = q(g("alpha_moments"), 50), rho1_median = q(g("rho1"), 50),
              frac_SC = mean(ph == "SC"), frac_band = mean(ph == "band"), frac_QE = mean(ph == "QE"),
              frac_no_stationary = mean(ph == "no stationary state"))
    G <- Filter(function(x) is.finite(x$ic_y1_inf) || is.finite(x$ic_alpha_inf), F)
    gg <- function(cname) sapply(G, function(x) x[[cname]])
    for (cname in c("y1", "y2", "alpha")) for (s_ in c("", "_inf", "_sup"))
      r[[paste0("ic_", cname, s_, "_median")]] <- q(gg(paste0("ic_", cname, s_)), 50)
    inside <- function(x, cname, val) isTRUE(x[[paste0("ic_", cname, "_inf")]] <= val &&
                                             val <= x[[paste0("ic_", cname, "_sup")]])
    for (pre in list(list("cov_", c(P$y1, P$y2)), list("cov_S_", e1e2))) {
      v <- pre[[2]]
      r[[paste0(pre[[1]], "y1")]] <- mean(sapply(G, inside, "y1", v[1]))
      r[[paste0(pre[[1]], "y2")]] <- mean(sapply(G, inside, "y2", v[2]))
      r[[paste0(pre[[1]], "y1y2")]] <- mean(sapply(G, function(x) inside(x, "y1", v[1]) && inside(x, "y2", v[2])))
    }
    r$cov_alpha <- mean(sapply(G, inside, "alpha", P$alpha))
    r$cov_SAD_alpha <- mean(sapply(G, function(x) inside(x, "alpha", x$alpha_moments)))
    r$zeros <- if (length(F)) mean(g("fraction_zeros")) else NA
    summary_rows[[length(summary_rows) + 1]] <- r
    txt <- sprintf(paste0("%-13s y1=%5.2f y2=%5.3f alpha=%.3f (%s) | %-5s n=%3d div=%2d | y1 %.3g [%.3g, %.3g] ",
                          "y2 %.3g [%.3g, %.3g] alpha %.3g [%.3g, %.3g] | simulated SAD alpha %.3g | ",
                          "SC %.2f band %.2f QE %.2f | coverage y1 %.2f y2 %.2f alpha %.2f | zeros %.2f | %.0f s"),
                   P$transect, P$y1, P$y2, P$alpha, phase(P$alpha), series, length(F), n_div,
                   r$ic_y1_median, r$ic_y1_inf_median, r$ic_y1_sup_median, r$ic_y2_median, r$ic_y2_inf_median,
                   r$ic_y2_sup_median, r$ic_alpha_median, r$ic_alpha_inf_median, r$ic_alpha_sup_median,
                   r$alpha_moments_median, r$frac_SC, r$frac_band, r$frac_QE, r$cov_S_y1, r$cov_S_y2,
                   r$cov_alpha, r$zeros, elapsed)
    cat(txt, "\n"); writeLines(txt, log_con); flush(log_con)
  }
}
writeLines(sprintf("transition band for S = %d: alpha between %.3f and %.3f", S_SIM, BAND[1], BAND[2]), log_con)
close(log_con)

to_df <- function(rows) {
  keys <- unique(unlist(lapply(rows, names)))
  df <- as.data.frame(lapply(setNames(keys, keys), function(k) sapply(rows, function(r)
    if (is.null(r[[k]])) NA else r[[k]])), stringsAsFactors = FALSE)
  for (cname in names(df)) if (is.double(df[[cname]]))
    df[[cname]] <- ifelse(is.na(df[[cname]]), "", sprintf("%.6g", df[[cname]]))
  df
}
write.csv(to_df(all_rows), file.path(OUT_DIR, "replicates.csv"), row.names = FALSE)
write.csv(to_df(summary_rows), file.path(OUT_DIR, "summary.csv"), row.names = FALSE)
cat("->", OUT_DIR, "\n")
