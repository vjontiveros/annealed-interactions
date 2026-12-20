# Data of the SM figure of the two regression stages (Fig. S1; drawn by notebook/figures.ipynb)
# Computed with the functions of R/gLV_moments.R.
#
# Community: simulations/output_simulations/method_figure/ (simulations/config_method_figure.yaml): S = 50, r = 1,
# sigma_env^2 = 0.05, mu = -2, sigma_int^2 = 1, stationary start, T = 1001 censuses with r Delta t = 0.2 (50 000
# transitions), no detection limit.
# (a) Stage 1: Delta log x against x and M(t), all the transitions, with the least-squares plane.
# (b) Stage 2: variance over species of the residuals of each census, divided by |b1|, against the corrected
#     regressor Sigma~(t); line: NNLS with the mean of 10^4 bootstrap resamples of the censuses; band: 15.87 and 84.13
#     percentiles of the lines of the resamples.
# Outputs in output/method_figure/: stage1_points.csv.gz (all the transitions), stage2_points.csv,
# stage2_band.csv (grid of Sigma~ with the fitted line and the band) and fit.csv (coefficients and estimates).
# Run from the repository root:  Rscript analyses/method_figure.R

suppressMessages(library(matrixStats))
source("R/gLV_moments.R")                        # nnls2_batch
SIM_DIR <- "simulations/output_simulations/method_figure"
OUT_DIR <- "output/method_figure"; B2 <- 1e4
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
set.seed(20261214)

sim_file <- list.files(SIM_DIR, "^Sim_0_.*\\.txt\\.gz$", full.names = TRUE)
if (length(sim_file) != 1) stop("expected one Sim_0_*.txt.gz file in ", SIM_DIR)
X <- as.matrix(read.table(gzfile(sim_file)))[, -1]
n_steps <- nrow(X) - 1; N <- ncol(X)
M1 <- rowMeans(X); S1 <- rowMeans(X^2)
x0 <- X[1:n_steps, ]; x1 <- X[-1, ]
y <- as.vector(log(x1) - log(x0)); x <- as.vector(x0); Mv <- rep(M1[1:n_steps], N)

# stage 1: least squares
fit <- .lm.fit(cbind(1, x, Mv), y); b <- fit$coefficients; b1a <- abs(b[2])
mres <- matrix(fit$residuals, n_steps, N)
sr <- rowVars(mres) / b1a
# corrected regressor
z <- S1 - mean(S1); rho1 <- sum(z[-1] * z[-length(z)]) / sum(z^2)
rb <- (1 + min(max(rho1, 0), 1)) / 2
St <- mean(S1[1:n_steps]) + rb * (S1[1:n_steps] - mean(S1[1:n_steps]))
# stage 2: bootstrap of the censuses with closed-form NNLS
C <- rmultinom(B2, n_steps, rep(1 / n_steps, n_steps))
cf <- nnls2_batch(rep(n_steps, B2), drop(crossprod(C, St)), drop(crossprod(C, St^2)), drop(crossprod(C, sr)),
                  drop(crossprod(C, St * sr)), drop(crossprod(C, sr^2)))
c0 <- mean(cf[, 1]); c1 <- mean(cf[, 2])

# estimates (r = 1 units)
mu <- b[3] / b1a; s <- (c0 * b1a) / (c0 * b1a + 2 * b[1]); q <- c1 * b1a * (b[1] + c0 * b1a / 2) / b[2]^2
rdt <- b[1] + c0 * b1a / 2
y1 <- s * (1 - mu) / (1 - s); y2 <- q * (1 - s) / (1 - mu); alpha <- (2 - y2) / (2 * y1 + y2)
cat(sprintf("%d transitions, %d censuses; rho_1 = %.3f; estimates: mu %.2f, sigma_env^2 %.3f, sigma_int^2 %.2f, r dt %.3f, alpha %.2f\n",
            length(y), nrow(X), rho1, mu, s, q, rdt, alpha))

con <- gzfile(file.path(OUT_DIR, "stage1_points.csv.gz"), "w")
write.csv(data.frame(x = signif(x, 7), M = signif(Mv, 7), dlogx = signif(y, 7)), con, row.names = FALSE)
close(con)
write.csv(data.frame(Sigma_tilde = St, var_residuals_over_b1 = sr), file.path(OUT_DIR, "stage2_points.csv"),
          row.names = FALSE)
gs <- seq(min(St), max(St), length.out = 100)
L <- outer(cf[, 1], rep(1, length(gs))) + outer(cf[, 2], gs)
write.csv(data.frame(Sigma_tilde = gs, fit = c0 + c1 * gs, band_inf = apply(L, 2, quantile, 0.1587),
                     band_sup = apply(L, 2, quantile, 0.8413)), file.path(OUT_DIR, "stage2_band.csv"),
          row.names = FALSE)
write.csv(data.frame(b0 = b[1], b1 = b[2], b2 = b[3], c0 = c0, c1 = c1, rho1 = rho1, mu = mu, sigma_env2 = s,
                     sigma_int2 = q, rdt = rdt, alpha = alpha, transitions = length(y), censuses = nrow(X)),
          file.path(OUT_DIR, "fit.csv"), row.names = FALSE)
cat("->", OUT_DIR, "\n")
