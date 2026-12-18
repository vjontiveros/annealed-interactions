# Estimates per core size and per community, with their intervals, and Table I.
#
# Inputs (from the repository root):
#   output/cores.csv                          core of each dataset (analyses/core_limits.py)
#   output/inference/moments_<f>.csv          estimator for every S (analyses/get_moments_loop.R);
#                                             row i (from 1) <-> S = i + 2
#   output/inference/replicates_<f>.csv.gz    1000 joint replicates (b0, b1, b2, c0, c1) per S
# Outputs in output/estimates/: estimates_per_S.csv, estimates_core.csv and table_I.tex.
#
# Units: those of the paper with r = 1 (time in units of 1/r; abundances divided by the carrying
# capacity K). From the coefficients of the two regressions (b0 = dt (r - sigma_env^2),
# b1 = -dt c, b2 = mu dt c; c0, c1 = intercept and slope of the residual variance against the
# stage-2 regressor, not normalised):
#   mu = b2/|b1|,  s = sigma_env^2/r = c0/(c0 + 2 b0),  q = r sigma_int^2 = c1 (b0 + c0/2)/b1^2,
#   r dt = b0 + c0/2,  K = (b0 + c0/2)/|b1|,
#   y1 = s (1 - mu)/(1 - s),  y2 = q (1 - s)/(1 - mu),  alpha = (2 - y2)/(2 y1 + y2),
#   M = (1 - s)/(1 - mu).
# gLV_moments.R saves c0 and c1 divided by |b1| of the central estimate (the stage-2 response is
# Var/|b1|), so here they are multiplied back by |beta1| of moments_<f>.csv at that S.
# Domain of a stationary SAD with alpha > 0: b1 < 0, mu < 1, r > sigma_env^2 (b0 > 0) and y2 < 2.
# Outside it alpha = 0 and the risk 1 - p1 = 1.
#
# Central values:
#  - per S (Fig. 3a): the estimator at that S (parameters from the bootstrap means of the
#    coefficients, i.e. moments_<f>.csv); interval: the 68 % interval anchored at the central value,
#    from the 1000 joint replicates of that S (bootstrap uncertainty only).
#  - per community (Table I): the mean over the S of the core of mu, s, q, r dt and K, and with that
#    mean sigma_int, sigma_env, y1, y2 and alpha; risk 1 - p1: mean over the S of the core.
#    Intervals: anchored at that central value, with the replicates of all the S of the core
#    together and the same weight for each S, so they combine the bootstrap uncertainty and that of
#    the core size. y1 and y2 only use replicates with M > 0; replicates without a stationary state
#    count as alpha = 0. If the anchored interval does not contain the central value (e.g. sigma_int
#    in ECNASAP, where no saved replicate is positive), Table I gives the central interval.
#
# Run from the repository root:  Rscript analyses/estimates.R

P_INF <- 15.87; P_SUP <- 84.13      # 68 % interval (+-1 standard deviation of a Gaussian)

DATASETS <- data.frame(
  file  = c("bci", "LZ_zoo", "Muggelsee_zoo", "Muggelsee_phyto",
            "ecnasap", "portal_rodents", "women_gut", "WVirginia"),
  label = c("BCI", "LZ", "LMz", "LMp", "ECNASAP", "PP", "WG", "NABBS"),
  stringsAsFactors = FALSE)

in_dir  <- "output/inference"
out_dir <- "output/estimates"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
cores <- read.csv("output/cores.csv", stringsAsFactors = FALSE)

# ------------------------------------------------------------------ functions
# Percentiles (in %) of v with weights w; with equal weights, R's default quantile (type 7).
weighted_percentiles <- function(v, w, qs) {
  o <- order(v, method = "radix"); v <- v[o]; w <- w[o]
  F <- (cumsum(w) - w) / (sum(w) - w[length(w)])
  approx(F, v, xout = qs / 100, rule = 2, ties = "ordered")$y
}

# 68 % interval anchored at the central value m: on each side of m, the 68 % of the replicates
# closest to it (with weights w). With u the fraction of replicates below m (ties count half), the
# ends are the percentiles (1 - c) u and u + c (1 - u), with c = 0.6826.
anchored_interval <- function(v, w, m) {
  cc <- (P_SUP - P_INF) / 100
  u <- (sum(w[v < m]) + 0.5 * sum(w[v == m])) / sum(w)
  weighted_percentiles(v, w, c(100 * (1 - cc) * u, 100 * (u + cc * (1 - u))))
}

derived <- function(mu, s, q, rdt, K, b1_negative = TRUE) {
  y1 <- s * (1 - mu) / (1 - s)
  y2 <- q * (1 - s) / (1 - mu)
  stat <- b1_negative & mu < 1 & s < 1 & K > 0
  stat[is.na(stat)] <- FALSE
  dom <- stat & !is.na(y2) & y2 < 2
  alpha <- ifelse(dom, (2 - y2) / (2 * y1 + y2), 0)
  M <- ifelse(stat, (1 - s) / (1 - mu), NA)
  list(mu = mu, s = s, q = q, rdt = rdt, K = K, y1 = y1, y2 = y2, alpha = alpha, domain = dom,
       stat = stat, M = M, sigma_int = suppressWarnings(sqrt(q)),
       sigma_env = suppressWarnings(sqrt(s)))
}

# Parameters of each joint replicate (c0, c1 not normalised)
parameters <- function(b0, b1, b2, c0, c1) {
  mu <- b2 / abs(b1)
  s <- c0 / (c0 + 2 * b0)
  q <- c1 * (b0 + c0 / 2) / b1^2
  rdt <- b0 + c0 / 2
  K <- rdt / abs(b1)
  y1 <- s * (1 - mu) / (1 - s)
  y2 <- q * (1 - s) / (1 - mu)
  stat <- b1 < 0 & mu < 1 & b0 > 0
  stat[is.na(stat)] <- FALSE
  dom <- stat & !is.na(y2) & y2 < 2
  alpha <- ifelse(dom, (2 - y2) / (2 * y1 + y2), 0)
  M <- ifelse(stat, (1 - s) / (1 - mu), NA)
  list(mu = mu, s = s, q = q, rdt = rdt, K = K, y1 = y1, y2 = y2, alpha = alpha, domain = dom,
       stat = stat, M = M, sigma_int = suppressWarnings(sqrt(q)),
       sigma_env = suppressWarnings(sqrt(s)))
}

# Estimator at row i of moments: mu, s = sigma_env2/r, q = sigma_int2, K = r, r dt = K |beta1|
moments_parameters <- function(m, i) {
  K <- m$r[i]
  derived(m$mu[i], m[["sigma_env2/r"]][i], m$sigma_int2[i], K * abs(m$beta1[i]), K, m$beta1[i] < 0)
}

# alpha at the edges of the transition band for S species: p_F = 1/S and p_F = exp(-1/ln S),
# with p_F = Q(alpha, alpha/S)^S
band_edges <- function(S) {
  pF <- function(al) pgamma(al / S, al, lower.tail = FALSE)^S
  c(uniroot(function(al) pF(al) - 1 / S, c(1e-4, 1), tol = 1e-12)$root,
    uniroot(function(al) pF(al) - exp(-1 / log(S)), c(1, 50), tol = 1e-12)$root)
}

# Risk of a species, 1 - p1 = 1 - Q(alpha, alpha/S); 1 if alpha = 0 (outside the domain)
risk <- function(alpha, S) {
  a <- ifelse(alpha > 0, alpha, 1)
  ifelse(alpha > 0, 1 - pgamma(a / S, a, lower.tail = FALSE), 1)
}

phase <- function(alpha, S) {
  e <- band_edges(S)
  if (alpha > e[2]) "SC" else if (alpha < e[1]) "QE" else "banda"
}

q3 <- function(v) if (length(v)) unname(quantile(v, c(0.5, P_INF / 100, P_SUP / 100))) else rep(NA, 3)
q3w <- function(v, w) if (length(v)) weighted_percentiles(v, w, c(50, P_INF, P_SUP)) else rep(NA, 3)

# ------------------------------------------------------------------ estimates
per_S <- list(); per_core <- list()
for (j in seq_len(nrow(DATASETS))) {
  f <- DATASETS$file[j]; k <- DATASETS$label[j]
  cr <- cores[cores$dataset == f, ]
  if (nrow(cr) != 1) stop("no core for ", f, " in output/cores.csv")
  Smin <- cr$S_lo; Smax <- cr$S_hi; Ss <- Smin:Smax

  m <- read.csv(file.path(in_dir, paste0("moments_", f, ".csv")), check.names = FALSE)
  m$S <- seq_len(nrow(m)) + 2
  R <- read.csv(gzfile(file.path(in_dir, paste0("replicates_", f, ".csv.gz"))))
  R <- R[R$S >= Smin & R$S <= Smax, ]

  acc <- setNames(replicate(13, list(), simplify = FALSE),
                  c("mu", "sigma_int", "sigma_env", "alpha", "risk", "y1", "y2", "rdt", "tau",
                    "domain", "q0", "w", "w_e"))
  point <- list(mu = c(), s = c(), q = c(), rdt = c(), K = c())
  rows_k <- list()
  for (S in Ss) {
    i <- which(m$S == S)
    r <- R[R$S == S, ]
    b1c <- abs(m$beta1[i])                          # c0, c1 back to non-normalised units
    p <- parameters(r$b0, r$b1, r$b2, r$c0 * b1c, r$c1 * b1c)
    rk <- risk(p$alpha, S)
    e <- p$stat
    tau <- 1 / (p$M[e] * p$rdt[e])
    pm <- moments_parameters(m, i)                  # central value: bootstrap means
    for (cname in names(point)) point[[cname]] <- c(point[[cname]], pm[[cname]])
    be <- band_edges(S)
    a3 <- q3(p$alpha)
    cen <- list(alpha = pm$alpha, risk = risk(pm$alpha, S), y1 = pm$y1, y2 = pm$y2, mu = pm$mu,
                sigma_int = pm$sigma_int, sigma_env = pm$sigma_env, rdt = pm$rdt,
                tau = 1 / (pm$M * pm$rdt))
    anc <- anchored_interval(p$alpha, rep(1, length(p$alpha)), cen$alpha)
    rows_k[[length(rows_k) + 1]] <- data.frame(
      dataset = k, S = S, alpha = cen$alpha, alpha_inf = a3[2], alpha_sup = a3[3],
      alpha_median = a3[1], out_of_domain = 1 - mean(p$domain), band_inf = be[1], band_sup = be[2],
      phase = phase(cen$alpha, S), risk = cen$risk, y1 = cen$y1, y2 = cen$y2, mu = cen$mu,
      sigma_int = cen$sigma_int, sigma_env = cen$sigma_env, rdt = cen$rdt, tau = cen$tau,
      MWSS = m$MWSS[i], rho1 = m$rho1[i], alpha_inf_anchored = anc[1], alpha_sup_anchored = anc[2])
    for (cname in c("mu", "sigma_int", "sigma_env", "alpha", "rdt"))
      acc[[cname]][[length(acc[[cname]]) + 1]] <- p[[cname]]
    acc$risk[[length(acc$risk) + 1]] <- rk
    acc$y1[[length(acc$y1) + 1]] <- p$y1[e]
    acc$y2[[length(acc$y2) + 1]] <- p$y2[e]
    acc$tau[[length(acc$tau) + 1]] <- tau
    acc$domain[[length(acc$domain) + 1]] <- p$domain
    acc$q0[[length(acc$q0) + 1]] <- p$q == 0
    acc$w[[length(acc$w) + 1]] <- rep(1 / length(p$alpha), length(p$alpha))
    acc$w_e[[length(acc$w_e) + 1]] <- rep(1 / length(p$alpha), sum(e))
  }
  rows_k <- do.call(rbind, rows_k)
  per_S[[k]] <- rows_k
  A <- lapply(acc, unlist)
  W <- A$w / sum(A$w)

  d <- list(dataset = k, S_min = Smin, S_max = Smax, n_S = length(Ss), n_replicates = length(A$alpha),
            out_of_domain = max(0, round(1 - sum(W * A$domain), 12)),
            fraction_sigma_int_zero = sum(W * A$q0),
            fraction_without_M = 1 - sum(A$w_e) / sum(A$w))
  for (cname in c("mu", "sigma_int", "sigma_env", "alpha", "risk", "rdt")) {   # central intervals
    v <- q3w(A[[cname]], A$w)
    d[paste0(cname, c("_median", "_inf", "_sup"))] <- as.list(v)
  }
  for (cname in c("y1", "y2", "tau")) {
    v <- q3w(A[[cname]], A$w_e)
    d[paste0(cname, c("_median", "_inf", "_sup"))] <- as.list(v)
  }
  P <- lapply(point, mean)                              # mean over the S of the core
  pc <- derived(P$mu, P$s, P$q, P$rdt, P$K)
  d$mu <- P$mu; d$sigma_int <- sqrt(P$q); d$sigma_env <- sqrt(P$s); d$rdt <- P$rdt
  d$alpha <- pc$alpha; d$y1 <- pc$y1; d$y2 <- pc$y2; d$tau <- 1 / (pc$M * P$rdt)
  d$risk <- mean(sapply(Ss, function(S) risk(pc$alpha, S)))
  for (cw in list(c("mu", "w"), c("sigma_int", "w"), c("sigma_env", "w"), c("alpha", "w"),
                  c("risk", "w"), c("rdt", "w"), c("y1", "w_e"), c("y2", "w_e"), c("tau", "w_e"))) {
    v <- anchored_interval(A[[cw[1]]], A[[cw[2]]], d[[cw[1]]])
    d[[paste0(cw[1], "_inf_anchored")]] <- v[1]; d[[paste0(cw[1], "_sup_anchored")]] <- v[2]
  }
  sel <- m$S >= Smin & m$S <= Smax
  d$prob_sigma_int_zero <- mean(m$frac_c1_zero[sel])    # with all the replicates
  d$prob_sigma_env_zero <- mean(m$frac_c0_zero[sel])
  d$n1 <- if ("n1" %in% names(m)) m$n1[sel][1] else NA
  d$n2 <- if ("n2" %in% names(m)) m$n2[sel][1] else NA
  d$rho1_median_core <- median(m$rho1[sel])
  ph <- table(factor(rows_k$phase, levels = c("SC", "banda", "QE")))
  d$phases_per_S <- paste(paste(names(ph)[ph > 0], ph[ph > 0]), collapse = ", ")
  per_core[[k]] <- d
}

fmt <- function(df) {
  for (cname in names(df)) if (is.double(df[[cname]]))
    df[[cname]] <- ifelse(is.na(df[[cname]]), "nan", sprintf("%.6g", df[[cname]]))
  df
}
write.csv(fmt(do.call(rbind, per_S)), file.path(out_dir, "estimates_per_S.csv"), row.names = FALSE)
core_df <- do.call(rbind, lapply(per_core, as.data.frame, stringsAsFactors = FALSE))
write.csv(fmt(core_df), file.path(out_dir, "estimates_core.csv"), row.names = FALSE)

# ------------------------------------------------------------------ Table I in LaTeX
num <- function(x, d) {
  t <- sprintf("%.*f", d, x)
  if (as.numeric(t) == 0) "0" else t
}
decimals <- function(lo, hi, m) {
  d <- max(0, 1 - floor(log10(m)))                     # two significant figures of the larger
  while (d < 5 && num(lo, d) == num(hi, d)) d <- d + 1
  d
}
scientific <- function(x) {
  e <- floor(log10(abs(x)))
  sprintf("%s\\times 10^{%d}", num(x / 10^e, 1), as.integer(e))
}
interval_tex <- function(lo, hi) {
  m <- max(abs(lo), abs(hi))
  if (m < 1e-8) return("$\\sim 0$")                     # more than 84 % of the replicates at 0
  if (lo == 0)
    return(sprintf("$(0, %s)$", if (hi >= 0.01) num(hi, decimals(0, hi, hi)) else scientific(hi)))
  if (lo > 0 && m / lo > 30) {                          # ends of very different orders of magnitude
    f_ <- function(x) if (x >= 0.01) num(x, decimals(0, x, x)) else scientific(x)
    return(sprintf("$(%s, %s)$", f_(lo), f_(hi)))
  }
  if (m >= 0.01) {
    d <- decimals(lo, hi, m)
    return(sprintf("$(%s, %s)$", num(lo, d), num(hi, d)))
  }
  e <- floor(log10(m))
  d <- decimals(lo / 10^e, hi / 10^e, m / 10^e)
  sprintf("$(%s, %s)\\times 10^{%d}$", num(lo / 10^e, d), num(hi / 10^e, d), as.integer(e))
}
central_tex <- function(x) {
  if (x == 0) return("0")
  if (abs(x) < 0.01) return(scientific(x))
  num(x, max(0, 1 - floor(log10(abs(x)))))             # two significant figures
}

L <- c("% Table I (analyses/estimates.R): central value (estimator with the bootstrap means, averaged over",
       "% the S of the core) and 68 % interval anchored at it, with the replicates of all the S of the core",
       "% together. If the anchored interval does not contain the central value: central interval.",
       "\\begin{tabular}{l|c|c|c|c|c|c}",
       paste0("Dataset & $\\widehat{\\mu}$ & $\\widehat{\\sigma}_{\\rm int}$ & $\\widehat{\\sigma}_{\\rm env}$ & ",
              "$\\widehat{\\alpha}$ & $1-p_1$ & $S$ interval \\\\"),
       "\\hline\\hline")
for (k in DATASETS$label) {
  d <- per_core[[k]]
  ends <- function(cname) {   # the anchored interval if it contains the central value; else the central one
    lo <- d[[paste0(cname, "_inf_anchored")]]; hi <- d[[paste0(cname, "_sup_anchored")]]
    if (lo <= d[[cname]] && d[[cname]] <= hi) c(lo, hi)
    else c(d[[paste0(cname, "_inf")]], d[[paste0(cname, "_sup")]])
  }
  cells <- sapply(c("mu", "sigma_int", "sigma_env", "alpha", "risk"), function(cname) {
    ee <- ends(cname); t <- interval_tex(ee[1], ee[2])
    sprintf("$%s$ %s", central_tex(d[[cname]]), if (startsWith(t, "$(")) t else sprintf("(%s)", t))
  })
  L <- c(L, sprintf("%-8s & %s & $[%d,%d]$\\\\", k, paste(cells, collapse = " & "),
                    as.integer(d$S_min), as.integer(d$S_max)))
}
L <- c(L, "\\hline\\hline", "\\end{tabular}")
writeLines(L, file.path(out_dir, "table_I.tex"))

for (k in DATASETS$label) {
  d <- per_core[[k]]
  g <- function(cname) sprintf("%.3g [%.3g, %.3g]", d[[cname]], d[[paste0(cname, "_inf_anchored")]],
                               d[[paste0(cname, "_sup_anchored")]])
  cat(sprintf("%-8s %-8s mu %-24s sigma_int %-22s sigma_env %-22s alpha %-24s 1-p1 %-22s %s\n", k,
              paste0(d$S_min, "-", d$S_max), g("mu"), g("sigma_int"), g("sigma_env"), g("alpha"),
              g("risk"), d$phases_per_S))
}
cat("->", out_dir, "\n")
