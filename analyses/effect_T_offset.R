# Origin of the offset between the alpha simulated with the inferred dynamics (analyses/effect_T.R) and the alpha of
# the data (SM, Sec. S6.2: table of the origin of the offset)
#
# For each dataset, communities of S species (S the midpoint of the core) are simulated with the per-pair parameters
# of the effect of T (simulations/output_simulations/effect_T/points.csv, written by analyses/effect_T.R design), and
# the ingredients of the actual sampling are added one at a time:
#   ideal   no detection limit, a census every r dt/5 and 5000 censuses (1000 actual census intervals);
#   dt      the actual census interval, 1000 censuses, no detection limit;
#   limit   the same series as dt, with the detection limit of the data relative to the mean abundance (abundances
#           below l_rel <x> recorded as zeros, as in analyses/effect_T.R);
#   T       in addition, the actual number of censuses: the 200 series of the effect of T
#           (output/effect_T/replicates_T.csv), i.e. the sampling of the figure of the effect of T.
# 100 communities in each of the steps ideal and dt. Each series is analysed as the data with R/gLV_moments.R for its
# S species, with the first stage fitted by least squares (B1 = 0, as analyses/core_test.R) and B2 = 1000 resamples
# in the second stage: only the medians over the series are used.
#
# Two steps (run from the repository root, after `Rscript analyses/effect_T.R design` and the analysis of the effect
# of T):
#   Rscript analyses/effect_T_offset.R design
#       writes simulations/output_simulations/effect_T_offset/points.csv and <dataset>/<step>/config.yaml;
#   Rscript analyses/effect_T_offset.R run [number of cores] [keep]
#       for each dataset and step (ideal, dt), runs the simulator (Python: the environment variable PYTHON, or python3
#       or python in the PATH) unless its series already exist, analyses them and deletes them (unless 'keep'); then
#       writes, in output/effect_T_offset/: replicates.csv (one row per series and step), summary.csv (medians per
#       dataset and step, and the ratio of the median alpha to the alpha of Table I), table_diag.tex (table of the SM)
#       and effect_T_offset.log.
# About 15 min with 2 cores; at most about 200 MB of simulated series on disk at a time (NABBS, step ideal).

R_COMM <- 100; SEED <- 20261210; N_IDEAL <- 5000; N_DT <- 1000; DT_MAX <- 0.02
B1 <- 0; B2 <- 1000
SIM_DIR <- "simulations/output_simulations/effect_T_offset"
OUT_DIR <- "output/effect_T_offset"
SIMULATOR <- "simulations/simulations_Nspecies_Dynamical_extra_species.py"
STEPS <- c("ideal", "dt", "limit", "T")

args <- commandArgs(trailingOnly = TRUE)
step <- if (length(args)) args[1] else "run"

# ================================================================== design
if (step == "design") {
  E <- read.csv("simulations/output_simulations/effect_T/points.csv", stringsAsFactors = FALSE)
  dir.create(SIM_DIR, showWarnings = FALSE, recursive = TRUE)
  for (j in seq_len(nrow(E))) {
    P <- E[j, ]
    for (s in c("ideal", "dt")) {
      path <- file.path(SIM_DIR, P$folder, s)
      dir.create(path, showWarnings = FALSE, recursive = TRUE)
      rdt <- if (s == "ideal") P$rdt / 5 else P$rdt                # census interval
      nsub <- ceiling(rdt / DT_MAX - 1e-9)                          # integration steps per census (step <= 0.02)
      writeLines(c(sprintf("# Offset of the effect of T (analyses/effect_T_offset.R design): %s, S = %d, step %s",
                           P$dataset, P$S, s),
                   sprintf("path : '%s'", path),
                   sprintf("dt : %.17g", rdt / nsub), sprintf("Nprint : %d", nsub),
                   sprintf("Nsteps : %d", (if (s == "ideal") N_IDEAL else N_DT) - 1), sprintf("Nspecies : %d", P$S),
                   "Nextra : 0", "x0 : stationary", "burn_in : auto",
                   sprintf("seed : %d", SEED + 10 * (j - 1) + (s == "dt")), "r : 1",
                   sprintf("mu : %.17g", P$mu), sprintf("sigma2_int : %.17g", P$sigma2_int),
                   sprintf("sigma2_env : %.17g", P$sigma2_env), sprintf("Nreal : %d", R_COMM), "fmt : '%.7g'"),
                 file.path(path, "config.yaml"))
    }
  }
  pts <- E[, c("dataset", "file", "folder", "S", "T", "rdt", "kappa", "mu", "sigma2_env", "sigma2_int", "alpha_data",
               "l_rel")]
  pts$communities <- R_COMM
  write.csv(pts, file.path(SIM_DIR, "points.csv"), row.names = FALSE)
  cat("->", SIM_DIR, "\n")
  quit(save = "no")
}

# ================================================================== run
suppressMessages(library(matrixStats))
source("R/gLV_moments.R")
n_cores <- if (length(args) > 1) as.integer(args[2]) else 1
keep <- length(args) > 2 && args[3] == "keep"
points <- read.csv(file.path(SIM_DIR, "points.csv"), stringsAsFactors = FALSE)
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

python_bin <- function() {
  for (p in c(Sys.getenv("PYTHON"), Sys.which(c("python3", "python")))) if (nzchar(p)) return(unname(p))
  stop("Python not found: set the environment variable PYTHON to its full path")
}

sim_files <- function(path) {
  f <- list.files(path, "^Sim_\\d+_.*\\.txt\\.gz$", full.names = TRUE)
  f[order(as.integer(sub("^Sim_(\\d+)_.*", "\\1", basename(f))))]
}

# Estimator for the S species of a series, as analyses/effect_T.R: abundances below thr recorded as zeros
estimate <- function(X, thr) {
  z <- X < thr
  if (all(z)) return(NULL)
  keep_m <- !z[-nrow(X), , drop = FALSE] & !z[-1, , drop = FALSE]
  if (sum(keep_m) < 10 || sum(rowSums(keep_m) >= 2) < 3) return(NULL)
  D <- X; D[z] <- 0
  m <- gLV_moments(D, ranks = ncol(D), off = min(X[!z]) / 10, B1 = B1, B2 = B2, n_keep = 1)
  s <- m[["sigma_env2/r"]]; q <- m$sigma_int2; mu <- m$mu
  y1 <- s * (1 - mu) / (1 - s); y2 <- q * (1 - s) / (1 - mu)
  dom <- isTRUE(m$beta1 < 0 && m$r > 0 && mu < 1 && s < 1 && y2 < 2)
  list(mu = mu, s = s, q = q, rdt = m$r * abs(m$beta1), y1 = y1, y2 = y2,
       alpha = if (dom) (2 - y2) / (2 * y1 + y2) else 0, domain = as.integer(dom), fraction_zeros = mean(z))
}

RNGkind("L'Ecuyer-CMRG")
log_con <- file(file.path(OUT_DIR, "effect_T_offset.log"), "w")
say <- function(txt) { cat(txt, "\n"); writeLines(txt, log_con); flush(log_con) }
rows <- list(); n_div <- list()
for (j in seq_len(nrow(points))) {
  P <- points[j, ]
  for (s in c("ideal", "dt")) {
    path <- file.path(SIM_DIR, P$folder, s)
    t0 <- Sys.time()
    if (length(sim_files(path)) < P$communities) {
      status <- system2(python_bin(), c(SIMULATOR, file.path(path, "config.yaml")), stdout = FALSE)
      if (status != 0 || length(sim_files(path)) < P$communities) stop("simulation failed: ", path)
    }
    files <- sim_files(path)
    t_sim <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    steps <- if (s == "ideal") "ideal" else c("dt", "limit")      # 'limit' reuses the series of 'dt'
    set.seed(SEED + 10 * j + (s == "dt"))
    res <- parallel::mclapply(seq_along(files), function(i) {
      X <- as.matrix(read.table(gzfile(files[i])))[, -1, drop = FALSE]
      if (!all(is.finite(X)) || any(X <= 0)) return("divergent")
      Filter(Negate(is.null), lapply(steps, function(st) {
        e <- tryCatch(estimate(X, if (st == "limit") P$l_rel * mean(X) else 0), error = function(err) NULL)
        if (is.null(e)) NULL else c(list(dataset = P$dataset, step = st, community = i - 1, S = P$S), e)
      }))
    }, mc.cores = n_cores, mc.set.seed = TRUE)
    for (st in steps) n_div[[paste(P$dataset, st)]] <- sum(sapply(res, identical, "divergent"))
    ok <- unlist(Filter(is.list, res), recursive = FALSE)
    rows <- c(rows, ok)
    for (st in steps) {
      v <- sapply(Filter(function(r) r$step == st, ok), function(r) r$alpha)
      say(sprintf("%-8s %-6s n = %3d (diverged %d) | median alpha %.4g, ratio to Table I %.3f | %.0f s simulation, %.0f s in all",
                  P$dataset, st, length(v), n_div[[paste(P$dataset, st)]], median(v), median(v) / P$alpha_data,
                  t_sim, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    }
    if (!keep) unlink(files)
  }
}
close(log_con)

# step T: the series of the effect of T (exactly the T censuses of the data and the same detection limit)
RT <- read.csv("output/effect_T/replicates_T.csv", stringsAsFactors = FALSE)
rep_df <- do.call(rbind, lapply(rows, as.data.frame, stringsAsFactors = FALSE))
rep_df <- rbind(rep_df, data.frame(dataset = RT$dataset, step = "T", community = RT$community, S = RT$S, mu = RT$mu,
                                   s = NA, q = NA, rdt = NA, y1 = RT$y1, y2 = RT$y2, alpha = RT$alpha,
                                   domain = RT$domain, fraction_zeros = RT$fraction_zeros))
rep_df$step <- factor(rep_df$step, STEPS)
rep_df <- rep_df[order(match(rep_df$dataset, points$dataset), rep_df$step, rep_df$community), ]
write.csv(rep_df, file.path(OUT_DIR, "replicates.csv"), row.names = FALSE)

summ <- list()
for (k in points$dataset) for (st in STEPS) {
  g <- rep_df[rep_df$dataset == k & rep_df$step == st, ]
  med <- function(cname) if (all(is.na(g[[cname]]))) NA else median(g[[cname]], na.rm = TRUE)
  a_data <- points$alpha_data[points$dataset == k]
  summ[[length(summ) + 1]] <- data.frame(
    dataset = k, step = st, n = nrow(g), divergent = if (st == "T") NA else n_div[[paste(k, st)]],
    mu = med("mu"), s = med("s"), q = med("q"), rdt = med("rdt"), y1 = med("y1"), y2 = med("y2"),
    alpha = med("alpha"), fraction_no_stationary = mean(g$alpha == 0), fraction_zeros = med("fraction_zeros"),
    alpha_data = a_data, ratio_alpha = med("alpha") / a_data)
}
S_df <- do.call(rbind, summ)
write.csv(S_df, file.path(OUT_DIR, "summary.csv"), row.names = FALSE)

L <- c("% Table of the SM, Sec. S6.2 (analyses/effect_T_offset.R): median of alpha in the simulated series divided by",
       "% the alpha of Table I. Ideal: no detection limit, censuses every Delta t/5 over 1000 actual census intervals",
       "% (100 series). The following columns add, in this order, the actual census interval (100 series), the detection",
       "% limit (the same series) and the actual number of censuses (the 200 series of the effect of T).",
       "\\begin{tabular}{lcccc}",
       "Dataset & Ideal & + actual $\\Delta t$ & + detection limit & + actual $T$ \\\\", "\\hline")
for (k in points$dataset) {
  r <- S_df[S_df$dataset == k, ]
  L <- c(L, sprintf("%-8s & %s \\\\", k, paste(sprintf("%.2f", r$ratio_alpha[match(STEPS, r$step)]), collapse = " & ")))
}
writeLines(c(L, "\\end{tabular}"), file.path(OUT_DIR, "table_diag.tex"))
cat("->", OUT_DIR, "\n")
