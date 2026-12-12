# Two-stage regression estimates for every core size S of each dataset (R/gLV_moments.R).
#
# Writes, for each dataset <f> (data/processed/<f>.RData):
#   output/inference/moments_<f>.csv        one row per S = 3, ..., ncol(data) (row i <-> S = i + 3,
#                                           counting rows from 0), with the estimates and the
#                                           diagnostics rho1, frac_c0_zero and frac_c1_zero;
#   output/inference/replicates_<f>.csv.gz  n_keep joint bootstrap replicates of
#                                           (b0, b1, b2, c0, c1) per S, with columns S and rep.
#
# To run a single dataset, define `datasets` before sourcing this script (see get_moments.R).
# Run from the repository root:  Rscript analyses/get_moments_loop.R

# Source packages and functions -------------------------------------------
source("R/packages.R")
source("R/gLV_moments.R")

# Define input and output directories -------------------------------------
folder <- "data/processed/"
output_folder <- "output/inference/"
dir.create(output_folder, showWarnings = FALSE, recursive = TRUE)

# Datasets used in the paper, unless `datasets` is already defined (LZ.RData is not used:
# the Lake Zurich analysis uses LZ_zoo)
if (!exists("datasets")) {
  datasets <- c("bci", "LZ_zoo", "Muggelsee_zoo", "Muggelsee_phyto",
                "ecnasap", "portal_rodents", "women_gut", "WVirginia")
}

# Parameters of the estimator ----------------------------------------------
min_S  <- 3      # minimum number of species in the core
B1     <- 1e4    # bootstrap resamples of the transitions (stage 1)
B2     <- 1e6    # bootstrap resamples of the instants (stage 2)
n_keep <- 1000   # joint replicates saved per S

# Loop over each dataset --------------------------------------------------
for (file_name in datasets) {

  # Load the abundance time series (object named 'data'). NA become zeros; the transitions
  # that involve a zero are excluded inside gLV_moments.
  load(file.path(folder, paste0(file_name, ".RData")))
  data[is.na(data)] <- 0

  max_S <- ncol(data)            # total number of species in the community
  least <- min(data[data > 0])   # minimum non-zero abundance
  off <- least / 10              # value of the zeros in M(t) and Sigma(t) only

  # Seed set once per dataset, before the loop over S, so each dataset's results do not depend
  # on which other datasets are run (the same with get_moments.R and with the whole loop)
  set.seed(123)

  # Estimates from min_S to max_S species (gLV_moments orders the species by abundance)
  moments <- gLV_moments(data = data, ranks = min_S:max_S, off = off,
                         B1 = B1, B2 = B2, n_keep = n_keep)

  # Save the estimates and the joint replicates
  write.csv(moments, file.path(output_folder, paste0("moments_", file_name, ".csv")),
            row.names = FALSE)
  rep_path <- file.path(output_folder, paste0("replicates_", file_name, ".csv.gz"))
  con <- gzfile(rep_path, "w")
  write.csv(attr(moments, "replicates"), con, row.names = FALSE)
  close(con)

  cat("Successfully processed and saved:", file_name, "\n")
}
