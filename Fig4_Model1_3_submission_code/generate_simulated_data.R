# Entirely simulated demonstration data; no participant records are used.
# All distribution and effect parameters below are illustrative choices.
# They were not estimated from the study cohort, and are not tuned to its AUCs.
generate_simulated_data <- function(n = 97L, seed = 20261213L) {
  stopifnot(length(n) == 1L, n >= 30L)
  set.seed(seed)
  age_z <- rnorm(n)
  bmi_z <- rnorm(n)
  issi_z <- rnorm(n)
  mir_z <- rnorm(n)
  hba_z <- rnorm(n)
  sex_code2 <- rbinom(n, 1, 0.5)
  probability <- plogis(0.05 + 0.60 * issi_z - 0.50 * mir_z +
    0.12 * bmi_z - 0.10 * age_z + 0.10 * hba_z + 0.08 * sex_code2)
  d <- data.frame(
    participant_index = sprintf("SIM%03d", seq_len(n)),
    remission = rbinom(n, 1, probability),
    post_ISSI2 = exp(log(100) + 0.4 * issi_z),
    baseline_BMI = 26 + 3 * bmi_z,
    Age = 48 + 10 * age_z,
    Gender_code2 = sex_code2,
    baseline_HbA1c = 9 + 1.2 * hba_z,
    pre_miR_502_3p = 2 * mir_z
  )
  if (length(unique(d$remission)) != 2L) stop("Simulated outcome has only one class.")
  d
}
# The simulated event count is random; 48/49 is not forced.
# No real data, real fitted coefficients, or patient-derived correlation matrix
# is needed. The miRNA variable is an arbitrary analysis-scale value.

