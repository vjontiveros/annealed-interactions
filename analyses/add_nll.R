# Adds the column NLL (Gaussian negative log-likelihood per transition, R/compute_MWSS.R) to the estimates of
# output/inference/moments_<f>.csv that were computed before R/gLV_moments.R returned it, without repeating the
# bootstrap.
#
# The NLL only needs the central coefficients (bootstrap means), which are recovered from the columns of
# moments_<f>.csv, and the data. As a check, the MWSS is recomputed in the same way and must agree with the saved
# column (relative difference below 1e-8); otherwise the dataset is left unchanged.
#
# Run from the repository root:
#   Rscript analyses/add_nll.R                       # every moments_<f>.csv with data in data/processed
#   Rscript analyses/add_nll.R LZ_zoo portal_rodents
#   Rscript analyses/add_nll.R --sim <simulation file> <name>
#       for output/inference_simulation/moments_<name>.csv (analyses/get_moments_simulation.R)
# moments_<f>.csv computed with the current R/gLV_moments.R already have the column; it is then recomputed
# and checked too.

source("R/gLV_moments.R")                     # compute_mwss and compute_nll (R/compute_MWSS.R)

in_dir <- "output/inference"
args <- commandArgs(trailingOnly = TRUE)
sim <- length(args) >= 1 && args[1] == "--sim"
if (sim) {                                    # simulated community: data from the simulation file
  if (length(args) < 3) stop("usage: Rscript analyses/add_nll.R --sim <simulation file> <name>")
  in_dir <- "output/inference_simulation"; sim_file <- args[2]; datasets <- args[3]
} else {
  datasets <- if (length(args)) args else sub("^moments_(.*)\\.csv$", "\\1", list.files(in_dir, "^moments_.*\\.csv$"))
}
min_S <- 3                                    # row i (from 0) <-> S = i + 3, as in analyses/get_moments_loop.R

nll_and_mwss <- function(data, m, off) {
  data <- as.matrix(data[, order(colSums(data), decreasing = TRUE)]) + 0.    # as in gLV_moments
  data_off <- data; data_off[data_off == 0] <- off
  res <- matrix(NA_real_, nrow(m), 2, dimnames = list(NULL, c("NLL", "MWSS")))
  for (k in seq_len(nrow(m))) {
    i <- min_S + k - 1
    x <- data[, 1:i, drop = FALSE]; xo <- data_off[, 1:i, drop = FALSE]
    M1 <- rowMeans(xo); S1 <- rowMeans(xo^2)
    N <- ncol(x); n_steps <- nrow(x) - 1
    x0 <- x[1:n_steps, , drop = FALSE]; x1 <- x[2:(n_steps + 1), , drop = FALSE]
    keep_m <- x0 > 0 & x1 > 0; keep <- as.vector(keep_m)
    tt <- rep(seq_len(n_steps), N)[keep]
    yv <- (log(as.vector(x1)) - log(as.vector(x0)))[keep]
    xv <- as.vector(x0)[keep]; Mv <- M1[tt]
    ok <- rowSums(keep_m) >= 2
    z <- S1 - mean(S1); rho1 <- sum(z[-1] * z[-length(z)]) / sum(z^2)
    rb <- (1 + min(max(rho1, 0), 1)) / 2
    SS_all <- S1[1:n_steps]; SS_all <- mean(SS_all[ok]) + rb * (SS_all - mean(SS_all[ok]))
    Sv <- SS_all[tt]
    # central coefficients from the saved columns (see the parameters block of gLV_moments)
    beta1 <- m$beta1[k]; ab1 <- abs(beta1); r <- m$r[k]
    c0 <- 2 * m[["sigma_env2/r"]][k] * r       # coefs2[1] (divided by |beta1|)
    c1 <- m$sigma_int2[k] / r                  # coefs2[2]
    b0 <- (r - c0 / 2) * ab1; b2 <- m$mu[k] * ab1
    res[k, ] <- c(compute_nll(yv, xv, Mv, Sv, b0, beta1, b2, c0 * ab1, c1 * ab1),
                  compute_mwss(yv, xv, Mv, Sv, b0, beta1, b2, c0 * ab1, c1 * ab1))
  }
  res
}

for (f in datasets) {
  path <- file.path(in_dir, paste0("moments_", f, ".csv"))
  rdata <- if (sim) sim_file else file.path("data/processed", paste0(f, ".RData"))
  if (!file.exists(path) || !file.exists(rdata)) { cat(f, ": no moments or no data, skipped\n"); next }
  m <- read.csv(path, check.names = FALSE)
  if (sim) data <- as.matrix(read.table(sim_file))[, -1] else load(rdata)   # object 'data'
  data[is.na(data)] <- 0
  off <- min(data[data > 0]) / 10
  r <- nll_and_mwss(data, m, off)
  dev <- max(abs(r[, "MWSS"] / m$MWSS - 1), na.rm = TRUE)
  if (!is.finite(dev) || dev > 1e-8) { cat(sprintf("%-16s MWSS not reproduced (max relative difference %.2g): unchanged\n", f, dev)); next }
  if ("NLL" %in% names(m)) {
    cat(sprintf("%-16s NLL already present; max |difference| %.2g\n", f, max(abs(m$NLL - r[, "NLL"]))))
    next
  }
  m$NLL <- r[, "NLL"]
  write.csv(m, path, row.names = FALSE)
  j <- diff(m$NLL); k <- which.max(j)
  cat(sprintf("%-16s MWSS reproduced (max rel. difference %.1e); NLL added; largest jump %.3f nats at S = %d\n",
              f, dev, j[k], k + min_S))
}
