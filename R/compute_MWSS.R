compute_mwss <- function(y, x1, x2, x3, beta0, beta1, beta2, a, b) {
  
  n <- length(y)
  p <- 5  # number of parameters: beta0, beta1, beta2, a, b
  
  # Mean and variance
  mu_hat    <- beta0 + beta1 * x1 + beta2 * x2
  sigma2_hat <- a + b * x3
  
  # Standardized residuals
  residuals_std <- (y - mu_hat) / sqrt(sigma2_hat)
  
  # WRSS and MWSS
  wrss <- sum(residuals_std^2)
  mwss <- wrss / (n - p)
  
  return(
    mwss          = mwss
  )
}

# Gaussian negative log-likelihood per transition of the two-stage model, with the same residuals and fitted
# variances as the MWSS (the constant log(2 pi) / 2 is left out): NLL = mean[log v + (y - m)^2 / v] / 2.
# A jump of more than 1 nat when one species is added means that this species alone multiplies the residual
# variance of the community by more than e^2 (analyses/core_limits.py).
compute_nll <- function(y, x1, x2, x3, beta0, beta1, beta2, a, b) {
  mu_hat     <- beta0 + beta1 * x1 + beta2 * x2
  sigma2_hat <- a + b * x3
  mean(log(sigma2_hat) + (y - mu_hat)^2 / sigma2_hat) / 2
}
