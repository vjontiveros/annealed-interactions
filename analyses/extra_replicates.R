# More saved bootstrap replicates in the core of some datasets
#
# In ECNASAP and WG more than 99 % of the replicates have sigma_int = 0 (c1 = 0), so the upper ends of the
# intervals of sigma_int and zeta_2 (Table I) depend on the few replicates with c1 > 0. This script reruns
# R/gLV_moments.R with the same seed and settings as analyses/get_moments_loop.R for S = 3, ..., S_hi (the upper
# edge of the core in output/cores.csv) and saves N_KEEP replicates per S instead of 1000. The saved replicates
# are the first n_keep of the bootstrap, so the estimates (moments) and the first 1000 replicates of each S are
# identical to those of get_moments_loop.R; the script checks it before replacing, in
# output/inference/replicates_<f>.csv.gz, the rows of S <= S_hi (the rows of S > S_hi are kept).
#
# Run from the repository root, after analyses/get_moments_loop.R and analyses/core_limits.py:
#   Rscript analyses/extra_replicates.R                  # ecnasap and women_gut, 10^4 replicates per S
#   Rscript analyses/extra_replicates.R ecnasap 10000    # one dataset, number of replicates per S
# About 3 min (ECNASAP) and 2 min (WG). Then run analyses/estimates.R.

source("R/packages.R")
source("R/gLV_moments.R")

args <- commandArgs(trailingOnly = TRUE)
datasets <- if (length(args) >= 1) args[1] else c("ecnasap", "women_gut")
N_KEEP <- if (length(args) >= 2) as.numeric(args[2]) else 1e4
B1 <- 1e4; B2 <- 1e6; min_S <- 3                          # as in analyses/get_moments_loop.R
in_dir <- "output/inference"
cores <- read.csv("output/cores.csv", stringsAsFactors = FALSE)

for (f in datasets) {
  S_hi <- cores$S_hi[cores$dataset == f]
  if (length(S_hi) != 1) stop("no core for ", f, " in output/cores.csv")
  load(file.path("data/processed", paste0(f, ".RData")))        # object 'data'
  data[is.na(data)] <- 0
  off <- min(data[data > 0]) / 10

  set.seed(123)                                                   # same seed and order of S as get_moments_loop.R
  t0 <- Sys.time()
  m <- gLV_moments(data = data, ranks = min_S:S_hi, off = off, B1 = B1, B2 = B2, n_keep = N_KEEP)

  # checks: same estimates and same first 1000 replicates as the saved results
  old_m <- read.csv(file.path(in_dir, paste0("moments_", f, ".csv")), check.names = FALSE)
  if (!isTRUE(all.equal(as.data.frame(m)[, names(old_m)], old_m[seq_len(nrow(m)), ], check.attributes = FALSE,
                        tolerance = 1e-12)))
    stop(f, ": the estimates differ from output/inference/moments_", f, ".csv")
  rep_path <- file.path(in_dir, paste0("replicates_", f, ".csv.gz"))
  R_old <- read.csv(gzfile(rep_path))
  R_new <- attr(m, "replicates")
  a <- R_old[R_old$S <= S_hi, ]; b <- R_new[R_new$rep <= max(R_old$rep), ]
  if (!isTRUE(all.equal(a, b, check.attributes = FALSE, tolerance = 1e-12)))
    stop(f, ": the first replicates differ from ", rep_path)

  out <- rbind(R_new, R_old[R_old$S > S_hi, ])
  con <- gzfile(rep_path, "w"); write.csv(out, con, row.names = FALSE); close(con)
  cat(sprintf("%-16s S = %d-%d: %g replicates per S (S > %d: %d) in %.1f min -> %s\n", f, min_S, S_hi, N_KEEP,
              S_hi, max(R_old$rep), as.numeric(difftime(Sys.time(), t0, units = "mins")), rep_path))
}
