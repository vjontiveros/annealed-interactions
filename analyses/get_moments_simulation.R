# Two-stage regression estimates for every core size S of a simulated community (R/gLV_moments.R),
# with the same settings as analyses/get_moments_loop.R for the real datasets.
#
# Usage, from the repository root:
#   Rscript analyses/get_moments_simulation.R <simulation file> [name] [B1] [B2] [n_keep]
# <simulation file>: output of simulations/simulations_Nspecies_Dynamical_extra_species.py (.txt or .txt.gz),
#                    one row per census, first column the time and then the abundances.
# name:   name of the outputs (default: the file name without extension);
# B1, B2: bootstrap resamples of the two stages (default 1e4 and 1e6, as for the data);
# n_keep: joint replicates saved per S (default 1000).
#
# Writes output/inference_simulation/moments_<name>.csv (row i, from 0, <-> S = i + 3) and
# output/inference_simulation/replicates_<name>.csv.gz, in the same format as output/inference/.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: Rscript analyses/get_moments_simulation.R <file> [name] [B1] [B2] [n_keep]")
sim_file <- args[1]
name   <- if (length(args) >= 2) args[2] else sub("\\.txt(\\.gz)?$", "", basename(sim_file))
B1     <- if (length(args) >= 3) as.numeric(args[3]) else 1e4
B2     <- if (length(args) >= 4) as.numeric(args[4]) else 1e6
n_keep <- if (length(args) >= 5) as.numeric(args[5]) else 1000

source("R/packages.R")
source("R/gLV_moments.R")

output_folder <- "output/inference_simulation/"
dir.create(output_folder, showWarnings = FALSE, recursive = TRUE)

# Abundances (time column dropped); zeros are handled as for the data
data <- as.matrix(read.table(sim_file))[, -1]
data[is.na(data)] <- 0
min_S <- 3
max_S <- ncol(data)
least <- min(data[data > 0])
off <- least / 10

set.seed(123)        # once, before the loop over S, as in get_moments_loop.R
t0 <- Sys.time()
moments <- gLV_moments(data = data, ranks = min_S:max_S, off = off, B1 = B1, B2 = B2, n_keep = n_keep)

write.csv(moments, file.path(output_folder, paste0("moments_", name, ".csv")), row.names = FALSE)
con <- gzfile(file.path(output_folder, paste0("replicates_", name, ".csv.gz")), "w")
write.csv(attr(moments, "replicates"), con, row.names = FALSE)
close(con)
cat(sprintf("Saved moments_%s.csv and replicates_%s.csv.gz (S = %d-%d, B1 = %g, B2 = %g) in %.1f min\n",
            name, name, min_S, max_S, B1, B2, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
