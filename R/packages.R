
# Packages used in this repository ----------------------------------------
# (base R packages such as stats and parallel are not listed: they come with R)

packages <- c("matrixStats", # rowVars in R/gLV_moments.R and the analyses
              "tidyverse",   # data preparation in data/*.R (dplyr, tidyr, readr, ...)
              "rgbif",       # downloads the ECNASAP data (data/ecnasap.R)
              "readxl",      # reads the women gut Excel file (data/women_gut.R)
              "httr"         # downloads the Lake Muggelsee data from BioTIME (data/mugelsee.R)
              )

# Check and install if needed ---------------------------------------------

installed <- rownames(installed.packages())
to_install <- setdiff(packages, installed)
if (length(to_install) > 0) install.packages(to_install)

# Load packages -----------------------------------------------------------

invisible(lapply(packages, function(pkg) {
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}))
