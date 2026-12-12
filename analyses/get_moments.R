# Two-stage regression estimates for a single dataset. It runs the same code as
# analyses/get_moments_loop.R (same parameters, seed and output files), restricted to `datasets`.
# Run from the repository root:  Rscript analyses/get_moments.R

datasets <- "Muggelsee_phyto"
source("analyses/get_moments_loop.R")
