# Outputs in output/sad/:
#   sad_ml.csv     dataset, S, alpha_ML, theta_ML (scale of x/mean(x)) and fraction of zeros and NA
#   figS_sad.pdf   histogram of x/theta (density, bins of width 0.5, log scale) and fitted Gamma density
#
# Run from the repository root:  Rscript analyses/alpha_gamma_MLE.R

DATASETS <- data.frame(
  file  = c("bci", "LZ_zoo", "Muggelsee_zoo", "Muggelsee_phyto",
            "ecnasap", "portal_rodents", "women_gut", "WVirginia"),
  label = c("BCI", "LZ", "LMz", "LMp", "ECNASAP", "PP", "WG", "NABBS"),
  stringsAsFactors = FALSE)

out_dir <- "output/sad"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
cores <- read.csv("output/cores.csv", stringsAsFactors = FALSE)

gamma_ml <- function(x) {
  g <- log(mean(x)) - mean(log(x))                     # > 0 unless all x are equal
  al <- uniroot(function(a) log(a) - digamma(a) - g, c(1e-8, 1e8), tol = 1e-12)$root
  c(alpha = al, theta = mean(x) / al)
}

res <- list()
for (j in seq_len(nrow(DATASETS))) {
  f <- DATASETS$file[j]; k <- DATASETS$label[j]
  cr <- cores[cores$dataset == f, ]
  if (nrow(cr) != 1) stop("no core for ", f, " in output/cores.csv")
  S <- cr$S_mid                                          # midpoint of the core (output/cores.csv)

  load(file.path("data/processed", paste0(f, ".RData")))          # object 'data'
  A <- as.matrix(data)
  A <- A[, order(colSums(A, na.rm = TRUE), decreasing = TRUE), drop = FALSE]
  x <- as.vector(A[, 1:S])
  ok <- !is.na(x) & x > 0
  zeros <- mean(!ok)
  x[!ok] <- 0.1 * min(x[ok])
  x <- x / mean(x)
  p <- gamma_ml(x)
  res[[k]] <- list(dataset = k, S = S, alpha_ML = unname(p["alpha"]), theta_ML = unname(p["theta"]),
                   fraction_zeros = zeros, z = x / p["theta"])
  cat(sprintf("%-8s S=%3d  alpha_ML=%.3f  zeros and NA: %.1f %%\n", k, S, p["alpha"], 100 * zeros))
}

tab <- do.call(rbind, lapply(res, function(r)
  data.frame(dataset = r$dataset, S = r$S, alpha_ML = sprintf("%.4g", r$alpha_ML),
             theta_ML = sprintf("%.4g", r$theta_ML), fraction_zeros = sprintf("%.4g", r$fraction_zeros))))
write.csv(tab, file.path(out_dir, "sad_ml.csv"), row.names = FALSE)

# ------------------------------------------------------------------ figure
pdf(file.path(out_dir, "figS_sad.pdf"), width = 7.0, height = 3.3, pointsize = 9)
par(mfrow = c(2, 4), mar = c(0, 0, 0, 0), oma = c(3.2, 4.2, 0.3, 0.3), mgp = c(2, 0.4, 0), tcl = -0.25)
xs <- seq(1e-4, 8, length.out = 800)
for (i in seq_along(res)) {
  r <- res[[i]]
  edges <- seq(0, ceiling(max(r$z) / 0.5) * 0.5 + 0.5, by = 0.5)
  h <- hist(r$z, breaks = edges, plot = FALSE)$density
  plot(NA, xlim = c(0, 8), ylim = c(1e-3, 10), log = "y", xaxs = "i", axes = FALSE)
  keep <- h > 0 & edges[-length(edges)] < 8
  rect(edges[-length(edges)][keep], 1e-3, pmin(edges[-1][keep], 8), h[keep], col = "lightgray", border = NA)
  lines(xs, dgamma(xs, shape = r$alpha_ML, scale = 1), lwd = 1)
  box()
  xl <- if (i %% 4 == 0) c(0, 2, 4, 6, 8) else c(0, 2, 4, 6, "")   # no "8" where two panels meet
  if (i > 4) axis(1, at = c(0, 2, 4, 6, 8), labels = xl) else axis(1, at = c(0, 2, 4, 6, 8), labels = FALSE)
  if (i %% 4 == 1) axis(2, at = 10^(-3:1), labels = c(expression(10^-3), expression(10^-2), expression(10^-1),
                                                       expression(10^0), expression(10^1)), las = 1)
  else axis(2, at = 10^(-3:1), labels = FALSE)
  legend("topright", legend = c(sprintf("(%s) %s", letters[i], r$dataset), sprintf("S = %d", r$S)),
         bty = "n", text.font = c(1, 3), cex = c(1, 0.9))
}
mtext(expression("scaled abundance, " * x / theta), side = 1, outer = TRUE, line = 2)
mtext("probability density", side = 2, outer = TRUE, line = 2.8)
invisible(dev.off())
cat("->", out_dir, "\n")
