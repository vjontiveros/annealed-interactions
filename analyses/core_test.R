# Synthetic test of the core criterion (SM): estimator for every S of the communities of
# simulations/output_simulations/core_test/ (simulations/core_test_design.py).
#
# Only the curves MWSS(S) and NLL(S) and the estimates at the true S are needed, so the first stage is the
# least-squares fit (B1 = 0) and the second stage has B2 = 1000 resamples of the instants.
# Writes output/core_test/moments.csv (one row per community and S). Then run analyses/core_test.py.
# Run from the repository root:  Rscript analyses/core_test.R [number of cores]

suppressMessages(library(matrixStats))
source("R/gLV_moments.R")
args <- commandArgs(trailingOnly = TRUE)
n_cores <- if (length(args)) as.integer(args[1]) else 1
SIM_DIR <- "simulations/output_simulations/core_test"; OUT_DIR <- "output/core_test"
B1 <- 0; B2 <- 1000; SEED <- 20261219
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
points <- read.csv(file.path(SIM_DIR, "points.csv"), stringsAsFactors = FALSE)

RNGkind("L'Ecuyer-CMRG")
rows <- list()
for (k in seq_len(nrow(points))) {
  P <- points[k, ]
  files <- sort(list.files(file.path(SIM_DIR, P$case), "^Sim_.*\\.txt\\.gz$", full.names = TRUE))
  set.seed(SEED + k); t0 <- Sys.time()
  res <- parallel::mclapply(files, function(f) {
    i <- as.integer(sub("^Sim_(\\d+)_.*", "\\1", basename(f)))
    d <- as.matrix(read.table(gzfile(f)))[, -1, drop = FALSE]; d[is.na(d)] <- 0
    m <- gLV_moments(d, ranks = 3:ncol(d), off = min(d[d > 0]) / 10, B1 = B1, B2 = B2, n_keep = 1)
    cbind(case = P$case, community = i, S = 3:ncol(d), m)
  }, mc.cores = n_cores, mc.set.seed = TRUE)
  rows <- c(rows, res)
  cat(sprintf("%-26s %d communities in %.0f s\n", P$case, length(files), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
write.csv(do.call(rbind, rows), file.path(OUT_DIR, "moments.csv"), row.names = FALSE)
cat("->", file.path(OUT_DIR, "moments.csv"), "\n")
