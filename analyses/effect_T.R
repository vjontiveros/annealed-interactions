# Effect of the number of censuses T on the real communities
#
# Two steps (run from the repository root):
#   Rscript analyses/effect_T.R design
#       writes simulations/output_simulations/effect_T/points.csv and <dataset>/config.yaml;
#   python simulations/effect_T_design.py
#       simulates the communities (one file per community in <dataset>/);
#   Rscript analyses/effect_T.R analyse [number of cores]
#       writes output/effect_T/: replicates_T.csv (one row per community), summary_T.csv (per dataset: percentiles
#       2.5, 16, 50, 84 and 97.5 of alpha, P(alpha > 1), fraction with alpha = 0, simulated and observed zeros, ...)
#       and effect_T.log.

R_COMM <- 200; SEED <- 20261209
B1 <- 1000; B2 <- 1000
SIM_DIR <- "simulations/output_simulations/effect_T"
OUT_DIR <- "output/effect_T"
P_INF <- 15.87; P_SUP <- 84.13

DATASETS <- data.frame(
  file  = c("bci", "LZ_zoo", "Muggelsee_zoo", "Muggelsee_phyto",
            "ecnasap", "portal_rodents", "women_gut", "WVirginia"),
  label = c("BCI", "LZ", "LMz", "LMp", "ECNASAP", "PP", "WG", "NABBS"),
  stringsAsFactors = FALSE)

args <- commandArgs(trailingOnly = TRUE)
step <- if (length(args)) args[1] else "analyse"

load_core <- function(f, S) {
  load(file.path("data/processed", paste0(f, ".RData")))          # object 'data'
  A <- as.matrix(data)
  A <- A[, order(colSums(A, na.rm = TRUE), decreasing = TRUE), drop = FALSE]
  least <- min(A[!is.na(A) & A > 0])
  A0 <- A; A0[is.na(A0)] <- 0
  list(T = nrow(A), least = least, core = A0[, 1:S, drop = FALSE])
}

# ================================================================== design
if (step == "design") {
  E <- read.csv("output/estimates/estimates_core.csv", stringsAsFactors = FALSE)
  CO <- read.csv("output/cores.csv", stringsAsFactors = FALSE)
  dir.create(SIM_DIR, showWarnings = FALSE, recursive = TRUE)
  rows <- list()
  for (j in seq_len(nrow(DATASETS))) {
    f <- DATASETS$file[j]; k <- DATASETS$label[j]
    d <- E[E$dataset == k, ]
    S <- CO$S_mid[CO$dataset == f]                      # midpoint of the core (output/cores.csv)
    dat <- load_core(f, S)
    kap <- 1 / (1 - d$mu / S)                           # per-pair parameters (SM, Sec. S6.1)
    mu <- d$mu * kap; se2 <- d$sigma_env^2; si2 <- (d$sigma_int * kap)^2 / (1 - 1 / S)
    M <- (1 - se2) / (1 - mu)
    if (M <= 0 || si2 * M >= 2) stop("no stationary state for ", k)
    nsub <- ceiling(d$rdt / 0.02 - 1e-9)
    folder <- sprintf("%d_%s", j - 1, k)
    rows[[j]] <- data.frame(dataset = k, file = f, folder = folder, S = S, T = dat$T, rdt = d$rdt,
                            dt = d$rdt / nsub, Nprint = nsub, kappa = kap, mu = mu, sigma2_env = se2,
                            sigma2_int = si2, M = M, alpha_data = d$alpha, l_rel = dat$least / mean(dat$core),
                            zeros_obs = mean(dat$core == 0), communities = R_COMM, seed = SEED + j - 1)
    dir.create(file.path(SIM_DIR, folder), showWarnings = FALSE)
    writeLines(c(sprintf("# Effect of T (analyses/effect_T.R design): %s, S = %d, T = %d, per-pair parameters", k, S,
                         dat$T),
                 sprintf("path : '%s'", file.path(SIM_DIR, folder)),
                 sprintf("dt : %.17g", d$rdt / nsub), sprintf("Nprint : %d", nsub),
                 sprintf("Nsteps : %d", dat$T - 1), sprintf("Nspecies : %d", S), "Nextra : 0",
                 "x0 : stationary", "burn_in : auto", sprintf("seed : %d", SEED + j - 1), "r : 1",
                 sprintf("mu : %.17g", mu), sprintf("sigma2_int : %.17g", si2), sprintf("sigma2_env : %.17g", se2),
                 sprintf("Nreal : %d", R_COMM), "fmt : '%.7g'"),
               file.path(SIM_DIR, folder, "config.yaml"))
  }
  write.csv(do.call(rbind, rows), file.path(SIM_DIR, "points.csv"), row.names = FALSE)
  cat("->", SIM_DIR, "\n")
  quit(save = "no")
}

# ================================================================== analyse
suppressMessages(library(matrixStats))
source("R/gLV_moments.R")
args_cores <- if (length(args) > 1) as.integer(args[2]) else 1
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
points <- read.csv(file.path(SIM_DIR, "points.csv"), stringsAsFactors = FALSE)

estimate <- function(X, thr) {
  z <- X < thr
  if (all(z)) return(NULL)
  keep <- !z[-nrow(X), , drop = FALSE] & !z[-1, , drop = FALSE]
  if (sum(keep) < 10 || sum(rowSums(keep) >= 2) < 3) return(NULL)
  D <- X; D[z] <- 0
  m <- gLV_moments(D, ranks = ncol(D), off = min(X[!z]) / 10, B1 = B1, B2 = B2, n_keep = 1)
  s <- m[["sigma_env2/r"]]; q <- m$sigma_int2; mu <- m$mu
  y1 <- s * (1 - mu) / (1 - s); y2 <- q * (1 - s) / (1 - mu)
  dom <- isTRUE(m$beta1 < 0 && m$r > 0 && mu < 1 && s < 1 && y2 < 2)
  list(alpha = if (dom) (2 - y2) / (2 * y1 + y2) else 0, domain = as.integer(dom), y1 = y1, y2 = y2, mu = mu,
       rho1 = m$rho1, fraction_zeros = mean(z))
}

RNGkind("L'Ecuyer-CMRG")
log_con <- file(file.path(OUT_DIR, "effect_T.log"), "w")
rows <- list(); summary_ <- list()
for (j in seq_len(nrow(points))) {
  P <- points[j, ]
  files <- file.path(SIM_DIR, P$folder, sprintf("Sim_%d_Temp_%.2f_mu_%.2f_sigma_%.2f_N_%d_extra_0.txt.gz",
                     seq_len(P$communities) - 1, P$sigma2_env, P$mu, sqrt(P$sigma2_int), P$S))
  set.seed(SEED + j)
  t0 <- Sys.time()
  res <- parallel::mclapply(seq_along(files), function(i) {
    X <- as.matrix(read.table(gzfile(files[i])))[, -1, drop = FALSE]
    if (!all(is.finite(X)) || any(X <= 0)) return("divergent")
    e <- tryCatch(estimate(X, P$l_rel * mean(X)), error = function(err) NULL)
    if (is.null(e)) return(NULL)
    c(list(dataset = P$dataset, community = i - 1, S = P$S, T = P$T), e)
  }, mc.cores = args_cores, mc.set.seed = TRUE)
  n_div <- sum(sapply(res, identical, "divergent"))
  ok <- Filter(is.list, res)
  rows <- c(rows, ok)
  v <- sapply(ok, function(r) r$alpha); zs <- sapply(ok, function(r) r$fraction_zeros)
  q <- function(p) unname(quantile(v, p / 100))
  r <- list(dataset = P$dataset, S = P$S, T = P$T, rdt = P$rdt, kappa = P$kappa, mu_sim = P$mu,
            sigma_env_sim = sqrt(P$sigma2_env), sigma_int_sim = sqrt(P$sigma2_int), alpha_data = P$alpha_data,
            n = length(v), n_divergent = n_div, alpha_p2 = q(2.5), alpha_p16 = q(P_INF), alpha_median = q(50),
            alpha_p84 = q(P_SUP), alpha_p97 = q(97.5), frac_alpha_above_1 = mean(v > 1),
            frac_no_stationary = mean(v == 0), zeros_sim = mean(zs), zeros_obs = P$zeros_obs, l_rel = P$l_rel)
  summary_[[j]] <- as.data.frame(r, stringsAsFactors = FALSE)
  txt <- sprintf(paste0("%-8s S=%3d T=%3d kappa=%.2f | alpha data %.3g | simulated: median %.3g (68%% %.3g-%.3g; ",
                        "95%% %.3g-%.3g), P(alpha>1) %.3f, alpha=0 %.3f | zeros sim %.2f obs %.2f | div %d | %.0f s"),
                 P$dataset, P$S, P$T, P$kappa, P$alpha_data, r$alpha_median, r$alpha_p16, r$alpha_p84, r$alpha_p2,
                 r$alpha_p97, r$frac_alpha_above_1, r$frac_no_stationary, r$zeros_sim, r$zeros_obs, n_div,
                 as.numeric(difftime(Sys.time(), t0, units = "secs")))
  cat(txt, "\n"); writeLines(txt, log_con); flush(log_con)
}
close(log_con)
rep_df <- do.call(rbind, lapply(rows, as.data.frame, stringsAsFactors = FALSE))
write.csv(rep_df, file.path(OUT_DIR, "replicates_T.csv"), row.names = FALSE)
write.csv(do.call(rbind, summary_), file.path(OUT_DIR, "summary_T.csv"), row.names = FALSE)
cat("->", OUT_DIR, "\n")
