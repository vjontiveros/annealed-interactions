# Two-stage regression estimates for one or more datasets. It runs the same code as
# analyses/get_moments_loop.R (same parameters, seed and output files), restricted to the datasets
# given on the command line, or to Muggelsee_phyto if none is given.
# Run from the repository root, e.g.:
#   Rscript analyses/get_moments.R Muggelsee_phyto
#   Rscript analyses/get_moments.R LZ_zoo portal_rodents

datasets <- commandArgs(trailingOnly = TRUE)
if (length(datasets) == 0) datasets <- "Muggelsee_phyto"
source("analyses/get_moments_loop.R")
