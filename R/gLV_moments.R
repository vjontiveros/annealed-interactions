source("R/compute_MWSS.R")

# Two-stage regression estimator of the annealed gLV parameters for the cores of size S in `ranks`.
#
# Stage 1: log x_i(t+1) - log x_i(t) = b0 + b1 x_i(t) + b2 M(t) + e_i(t), over valid transitions.
# Stage 2: Var_i[e_i(t)] / |b1| = c0 + c1 S~(t)  (non-negative least squares), over valid instants.

nnls2_batch <- function(n, Sx, Sxx, Sy, Sxy, Syy) {
  den <- n * Sxx - Sx^2
  b <- (n * Sxy - Sx * Sy) / den
  a <- (Sy - b * Sx) / n
  # one-coefficient fits, clipped at 0, and their residual sums of squares
  a1 <- pmax(Sy / n, 0)
  rss1 <- Syy - 2 * a1 * Sy + a1^2 * n
  b2 <- ifelse(Sxx > 0, pmax(Sxy / Sxx, 0), 0)
  rss2 <- Syy - 2 * b2 * Sxy + b2^2 * Sxx
  interior <- is.finite(den) & den > 0 & a >= 0 & b >= 0
  use1 <- !interior & rss1 <= rss2
  use2 <- !interior & !use1
  a[use1] <- a1[use1]; b[use1] <- 0
  a[use2] <- 0;        b[use2] <- b2[use2]
  cbind(a, b)
}

gLV_moments <- function(data, ranks, off = 0, B1 = 1e4, B2 = 1e6, n_keep = 1000,
                        chunk2 = 1e4) {
  data <- as.matrix(data[, order(colSums(data), decreasing = TRUE)]) + 0.
  data_off <- data
  data_off[data_off == 0] <- off     # only for M(t) and Sigma(t)

  out <- as.data.frame(matrix(NA, nrow = length(ranks), ncol = 15))
  colnames(out) <- c("sigma_env2/r", "mu", "sigma_int2", "r", "beta1",
                     "e_sigma_env2/r", "e_mu", "e_sigma_int2", "e_r", "e_beta1", "MWSS",
                     "rho1", "frac_c0_zero", "frac_c1_zero", "NLL")
  reps <- vector("list", length(ranks))
  out_line <- 1

  for (i in ranks) {
    x  <- data[, 1:i, drop = FALSE]
    xo <- data_off[, 1:i, drop = FALSE]
    M1 <- rowMeans(xo)
    S1 <- rowMeans(xo^2)
    N <- ncol(x)
    n_steps <- nrow(x) - 1

    # ---------------- valid transitions (A1.1)
    x0 <- x[1:n_steps, , drop = FALSE]
    x1 <- x[2:(n_steps + 1), , drop = FALSE]
    keep_m <- x0 > 0 & x1 > 0                       # n_steps x N
    keep <- as.vector(keep_m)
    tt <- rep(seq_len(n_steps), N)[keep]            # instant of each valid transition

    yv <- (log(as.vector(x1)) - log(as.vector(x0)))[keep]
    xv <- as.vector(x0)[keep]
    Mv <- M1[tt]

    # ---------------- stage 1: OLS and bootstrap of the transitions
    n <- length(yv)
    Z <- cbind(1, xv, Mv)
    fit1 <- .lm.fit(Z, yv)
    res <- fit1$residuals

    # regressors standardised for a well-conditioned 3 x 3 system; coefficients converted back
    mx <- mean(xv); sx <- sd(xv); mM <- mean(Mv); sM <- sd(Mv)
    xs <- (xv - mx) / sx; Ms <- (Mv - mM) / sM
    ZZ <- cbind(1, xs, Ms, xs^2, xs * Ms, Ms^2, yv, xs * yv, Ms * yv)
    boot_coefs_1 <- matrix(NA_real_, nrow = max(B1, 1), ncol = 3)
    if (B1 == 0) boot_coefs_1[1, ] <- fit1$coefficients    # B1 = 0: least-squares fit, no bootstrap
    for (b in seq_len(B1)) {
      w <- tabulate(sample.int(n, n, replace = TRUE), n)
      s <- drop(crossprod(w, ZZ))
      XtX <- matrix(c(s[1], s[2], s[3],
                      s[2], s[4], s[5],
                      s[3], s[5], s[6]), 3, 3)
      g <- solve(XtX, s[7:9])
      b1 <- g[2] / sx; b2 <- g[3] / sM
      boot_coefs_1[b, ] <- c(g[1] - b1 * mx - b2 * mM, b1, b2)
    }
    coefs1 <- colMeans(boot_coefs_1)
    err1 <- apply(boot_coefs_1, 2, sd)
    beta1 <- coefs1[2]

    # ---------------- stage 2 variables: variance per instant and corrected regressor
    mres <- matrix(NA_real_, nrow = n_steps, ncol = N)
    mres[keep_m] <- res                             # same column-major order as `keep`
    n_valid <- rowSums(!is.na(mres))
    ok <- n_valid >= 2
    sr_all <- rowVars(mres, na.rm = TRUE) / abs(beta1)

    z <- S1 - mean(S1)
    rho1 <- sum(z[-1] * z[-length(z)]) / sum(z^2)
    rb <- (1 + min(max(rho1, 0), 1)) / 2
    SS_all <- S1[1:n_steps]
    SS_all <- mean(SS_all[ok]) + rb * (SS_all - mean(SS_all[ok]))

    sr <- sr_all[ok]
    SS <- SS_all[ok]
    Sv <- SS_all[tt]                                # corrected Sigma for the MWSS
    n2 <- length(sr)

    # ---------------- stage 2: bootstrap of the instants with closed-form NNLS
    boot_coefs <- matrix(NA_real_, nrow = B2, ncol = 2)
    done <- 0
    while (done < B2) {
      m <- min(chunk2, B2 - done)
      C <- rmultinom(m, n2, rep(1 / n2, n2))       # n2 x m multiplicities
      boot_coefs[done + seq_len(m), ] <- nnls2_batch(
        n = rep(n2, m),
        Sx = drop(crossprod(C, SS)),  Sxx = drop(crossprod(C, SS^2)),
        Sy = drop(crossprod(C, sr)),  Sxy = drop(crossprod(C, SS * sr)),
        Syy = drop(crossprod(C, sr^2)))
      done <- done + m
    }
    coefs2 <- colMeans(boot_coefs)
    err2 <- apply(boot_coefs, 2, sd)

    # ---------------- parameters
    rminusT <- coefs1[1] / abs(beta1)
    mu <- coefs1[3] / abs(beta1)
    T_est <- coefs2[1] / 2
    r <- rminusT + T_est
    ToverR <- T_est / r
    sigma2 <- coefs2[2] * r

    mrss <- compute_mwss(yv, xv, Mv, Sv, coefs1[1], coefs1[2], coefs1[3],
                         coefs2[1] * abs(beta1), coefs2[2] * abs(beta1))
    nll <- compute_nll(yv, xv, Mv, Sv, coefs1[1], coefs1[2], coefs1[3],
                       coefs2[1] * abs(beta1), coefs2[2] * abs(beta1))

    out[out_line, ] <- c(ToverR, mu, sigma2, r, beta1, err2[1] / r,
                         err1[3] / abs(beta1), err2[2] * r, err1[1] / abs(beta1), err1[2], mrss,
                         rho1, mean(boot_coefs[, 1] == 0), mean(boot_coefs[, 2] == 0), nll)

    # ---------------- joint replicates
    j <- seq_len(min(n_keep, B2))
    j1 <- (j - 1) %% max(B1, 1) + 1
    reps[[out_line]] <- data.frame(S = i, rep = j,
                                   b0 = boot_coefs_1[j1, 1], b1 = boot_coefs_1[j1, 2],
                                   b2 = boot_coefs_1[j1, 3],
                                   c0 = boot_coefs[j, 1], c1 = boot_coefs[j, 2])
    out_line <- out_line + 1
  }
  attr(out, "replicates") <- do.call(rbind, reps)
  out
}
