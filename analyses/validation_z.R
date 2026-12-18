# Standardised errors of the parameter estimates with synthetic communities
# Input: simulations/output_simulations/validation_z/<case>/ (simulations/validation_z_design.py): S = 50, r = 1,
# 1000 communities per case, x0 = 1/S, 1001 censuses with Delta t = 0.02.
#   (a) sigma_env^2 = 0.1,  mu = 0,  sigma_int = 0
#   (b) sigma_env^2 = 0.05, mu = -2, sigma_int^2 = 0.25
# Estimation: R/gLV_moments.R, with stage 1 the least-squares fit (B1 = 0) and B2 = 1000 bootstrap resamples in stage 2.
# Outputs in output/validation_z/: estimates_z.csv (one row per community) and summary_z.csv (per case and parameter:
# true and effective value, mean, median, sd, relative bias, median and quartiles of z).
# Run from the repository root:  Rscript analyses/validation_z.R [number of cores]

suppressMessages(library(matrixStats))
source("R/gLV_moments.R")
SIM_DIR <- "simulations/output_simulations/validation_z"; OUT_DIR <- "output/validation_z"
S <- 50; DT <- 0.02; N_COMM <- 1000; B1 <- 0; B2 <- 1000; SEED <- 20261208
CASES <- data.frame(case = c("a", "b"), s_env2 = c(0.10, 0.05), mu = c(0, -2), s_int2 = c(0, 0.25))
args <- commandArgs(trailingOnly = TRUE); n_cores <- if (length(args)) as.integer(args[1]) else 1
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

RNGkind("L'Ecuyer-CMRG")
rows <- list()
for (k in seq_len(nrow(CASES))) {
  C <- CASES[k, ]
  files <- file.path(SIM_DIR, C$case, sprintf("Sim_%d_Temp_%.2f_mu_%.2f_sigma_%.2f_N_%d_extra_0.txt.gz",
                     seq_len(N_COMM) - 1, C$s_env2, C$mu, sqrt(C$s_int2), S))
  set.seed(SEED + k)
  t0 <- Sys.time()
  res <- parallel::mclapply(seq_along(files), function(i) {
    X <- as.matrix(read.table(gzfile(files[i])))[, -1, drop = FALSE]
    if (!all(is.finite(X)) || any(X <= 0)) return(NULL)
    m <- gLV_moments(X, ranks = S, off = 0, B1 = B1, B2 = B2, n_keep = 1)
    data.frame(case = C$case, community = i - 1, s = m[["sigma_env2/r"]], mu = m$mu, q = m$sigma_int2,
               K = m$r, dt = -m$beta1, rho1 = m$rho1)
  }, mc.cores = n_cores, mc.set.seed = TRUE)
  bad <- sum(sapply(res, is.null))
  rows <- c(rows, Filter(Negate(is.null), res))
  cat(sprintf("case (%s): %d communities in %.0f s; not estimated (non-positive or non-finite abundances): %d\n",
              C$case, N_COMM, as.numeric(difftime(Sys.time(), t0, units = "secs")), bad))
}
E <- do.call(rbind, rows)
write.csv(E, file.path(OUT_DIR, "estimates_z.csv"), row.names = FALSE)

summ <- list()
for (k in seq_len(nrow(CASES))) {
  C <- CASES[k, ]; kap <- 1 + C$mu / S
  true <- c(s = C$s_env2, mu = C$mu, q = C$s_int2, K = 1, dt = DT)
  eff <- c(s = C$s_env2, mu = C$mu / kap, q = C$s_int2 * (1 - 1 / S) / kap^2, K = 1 / kap, dt = kap * DT)
  e <- E[E$case == C$case, ]
  for (p in names(true)) {
    x <- e[[p]]; sd_ <- sd(x); z <- (x - true[p]) / sd_
    summ[[length(summ) + 1]] <- data.frame(case = C$case, parameter = p, true = true[p], effective = eff[p],
      mean = mean(x), median = median(x), sd = sd_,
      relative_bias = if (true[p] != 0) (mean(x) - true[p]) / true[p] else NA,
      relative_bias_effective = if (eff[p] != 0) (mean(x) - eff[p]) / eff[p] else NA,
      z_median = median(z), z_mean = mean(z), z_p25 = unname(quantile(z, 0.25)), z_p75 = unname(quantile(z, 0.75)))
  }
  cat(sprintf("(%s) rho_1 of Sigma: median %.4f (min %.4f)\n", C$case, median(e$rho1), min(e$rho1)))
}
summ <- do.call(rbind, summ); rownames(summ) <- NULL
write.csv(summ, file.path(OUT_DIR, "summary_z.csv"), row.names = FALSE)
print(format(summ[, c("case", "parameter", "true", "effective", "mean", "sd", "relative_bias",
                      "relative_bias_effective", "z_median")], digits = 4), row.names = FALSE)
cat("->", OUT_DIR, "\n")
