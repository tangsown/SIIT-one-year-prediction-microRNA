# Two-stage percentile CI for a fixed-formula Harrell-corrected empirical AUC.
# Outer resampling repeats development and its inner optimism correction.
# No historical feature selection is reconstructed by this procedure.
two_stage_auc_ci <- function(formula, data, outer_B, inner_B, seed) {
  x <- stats::model.matrix(formula, data = data)
  y <- data$remission
  n <- length(y)
  fit_beta <- function(xx, yy) {
    f <- suppressWarnings(tryCatch(stats::glm.fit(xx, yy, family = stats::binomial(),
      control = list(maxit = 100L)), error = function(e) NULL))
    if (is.null(f) || !isTRUE(f$converged) || any(!is.finite(f$coefficients))) return(NULL)
    f$coefficients
  }
  set.seed(seed)
  corrected <- apparent <- rep(NA_real_, outer_B)
  inner_success <- integer(outer_B)
  for (b in seq_len(outer_B)) {
    ib <- sample.int(n, n, replace = TRUE)
    xb <- x[ib, , drop = FALSE]; yb <- y[ib]
    if (length(unique(yb)) < 2L) next
    beta <- fit_beta(xb, yb)
    if (is.null(beta)) next
    apparent[b] <- fig4_auc_value(yb, as.numeric(stats::plogis(xb %*% beta)))
    optimism <- rep(NA_real_, inner_B)
    for (j in seq_len(inner_B)) {
      ij <- sample.int(n, n, replace = TRUE)
      xj <- xb[ij, , drop = FALSE]; yj <- yb[ij]
      if (length(unique(yj)) < 2L) next
      betaj <- fit_beta(xj, yj)
      if (is.null(betaj)) next
      pj <- as.numeric(stats::plogis(xj %*% betaj))
      pb <- as.numeric(stats::plogis(xb %*% betaj))
      optimism[j] <- fig4_auc_value(yj, pj) - fig4_auc_value(yb, pb)
    }
    inner_success[b] <- sum(is.finite(optimism))
    if (inner_success[b] >= ceiling(0.9 * inner_B)) {
      corrected[b] <- apparent[b] - mean(optimism, na.rm = TRUE)
    }
  }
  valid <- is.finite(corrected)
  if (sum(valid) < ceiling(0.9 * outer_B)) stop("Too many failed two-stage outer fits.")
  list(ci = unname(stats::quantile(corrected[valid], c(0.025, 0.975), type = 7)),
    distribution = data.frame(outer_replicate = seq_len(outer_B),
      apparent_auc_outer = apparent, optimism_corrected_auc_outer = corrected,
      successful_inner_bootstraps = inner_success),
    successful_outer = sum(valid), minimum_successful_inner = min(inner_success[valid]))
}
