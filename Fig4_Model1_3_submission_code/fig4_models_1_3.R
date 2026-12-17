# Fig. 4 Models 1-3: portable reviewer demonstration, simulated data only.
# No participant files, archived study results, private paths or fitted study
# parameters are read. See README and DATA_AND_CODE_AVAILABILITY.md.
# Statistical formulas and bootstrap procedures match the fixed-model workflow.
# Run via run_demo.R; this file does not export anything on its own.

if (!exists("fig4_public_config",inherits=FALSE)) {
  stop("Use run_demo.R to generate simulated inputs and configure this analysis.")
}
fig4_config <- utils::modifyList(list(
  bootstrap_B=1000L, ci_outer_B=2000L, ci_inner_B=100L,
  analysis_seed=20261130L, calibration_seed=20261207L,
  calibration_points=100L, calibration_quantiles=c(0.05,0.95),
  roc_smooth_display=TRUE, roc_smooth_method="binormal", roc_smooth_n=512L,
  threshold_line_alpha=0.4, threshold_grid=seq(0,0.99,by=0.01),
  decision_positive="remission", font_family="Arial",
  dataset_kind="SIMULATED",run_profile="FULL"
), fig4_public_config)
if (!identical(fig4_config$dataset_kind,"SIMULATED")) {
  stop("This public demonstration is configured for simulated data only.")
}
fig4_output_dir <- fig4_config$output_dir
required <- c("ggplot2","pROC","rms","riskRegression","rmda","regplot","patchwork","openxlsx")
missing <- required[!vapply(required,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop("Run install_dependencies.R; missing: ",paste(missing,collapse=", "))
suppressPackageStartupMessages(library(ggplot2))
fig4_colours <- c(Model_1="#377DB8",Model_2="#4DAE49",Model_3="#E31A1C")

# Analysis-ready CSV schema, explicitly validated; no workbook matching is needed.
fig4_data_raw <- utils::read.csv(fig4_config$data_file,check.names=FALSE)
expected <- c("participant_index","remission","post_ISSI2","baseline_BMI","Age",
              "Gender_code2","baseline_HbA1c","pre_miR_502_3p")
stopifnot(identical(names(fig4_data_raw),expected),
  nrow(fig4_data_raw)==97L,
  !anyDuplicated(fig4_data_raw$participant_index),
  all(grepl("^SIM[0-9]+$",fig4_data_raw$participant_index)),
  all(complete.cases(fig4_data_raw)),
  all(is.finite(as.matrix(fig4_data_raw[,-1]))),
  all(fig4_data_raw$remission %in% 0:1),
  length(unique(fig4_data_raw$remission))==2L,
  all(fig4_data_raw$Gender_code2 %in% 0:1))

# Five continuous predictors use one-SD scaling; affine scaling leaves ordinary
# logistic fitted probabilities unchanged. Sex is code 2 versus code 1.
fig4_continuous <- c("post_ISSI2", "baseline_BMI", "Age", "baseline_HbA1c", "pre_miR_502_3p")
fig4_data <- fig4_data_raw
fig4_scaling <- data.frame(
  feature = fig4_continuous,
  center = vapply(fig4_data_raw[fig4_continuous], mean, numeric(1)),
  scale = vapply(fig4_data_raw[fig4_continuous], stats::sd, numeric(1)), row.names = NULL
)
stopifnot(all(fig4_scaling$scale > 0))
for (j in seq_len(nrow(fig4_scaling))) {
  k <- fig4_scaling$feature[j]
  fig4_data[[k]] <- (fig4_data_raw[[k]] - fig4_scaling$center[j]) / fig4_scaling$scale[j]
}
fig4_features <- list(
  Model_1 = c("post_ISSI2", "baseline_BMI", "Age", "Gender_code2", "baseline_HbA1c"),
  Model_2 = "pre_miR_502_3p",
  Model_3 = c("post_ISSI2", "baseline_BMI", "Age", "Gender_code2", "baseline_HbA1c", "pre_miR_502_3p")
)

fig4_formulas <- lapply(fig4_features, stats::reformulate, response = "remission")


# Full-data fits, coefficients and Harrell correction.
fig4_fit_safe <- function(formula, data) {
  warning_text <- character()
  fit <- tryCatch(withCallingHandlers(
    stats::glm(formula, data = data, family = stats::binomial(),
               na.action = stats::na.fail),
    warning = function(w) {
      warning_text <<- c(warning_text, conditionMessage(w)); invokeRestart("muffleWarning")
    }), error = function(e) NULL)
  valid <- !is.null(fit) && isTRUE(fit$converged) && all(is.finite(stats::coef(fit)))
  list(fit = fit, valid = valid, warnings = paste(unique(warning_text), collapse = " | "))
}
fig4_fit_objects <- lapply(fig4_formulas, fig4_fit_safe, data = fig4_data)
if (!all(vapply(fig4_fit_objects, function(x) x$valid, logical(1)))) stop("Full-data fit failed.")
fig4_models <- lapply(fig4_fit_objects, function(x) x$fit)
fig4_models_raw <- lapply(fig4_formulas, function(f) {
  obj <- fig4_fit_safe(f, fig4_data_raw)
  if (!obj$valid) stop("Raw-unit model fit failed.")
  obj$fit
})
fig4_probabilities <- lapply(fig4_models, stats::predict, type = "response")
for (m in names(fig4_models)) stopifnot(max(abs(fig4_probabilities[[m]] -
    stats::predict(fig4_models_raw[[m]], type = "response"))) < 1e-8)

fig4_term_labels <- c("(Intercept)" = "Intercept", post_ISSI2 = "Post-SIIT ISSI-2",
  baseline_BMI = "Baseline BMI", Age = "Age", Gender_code2 = "Sex: code 2 vs code 1",
  baseline_HbA1c = "Baseline HbA1c", pre_miR_502_3p = "Baseline miR-502-3p")
fig4_regression_table <- do.call(rbind, lapply(names(fig4_models), function(m) {
  s <- stats::coef(summary(fig4_models[[m]]))
  r <- stats::coef(summary(fig4_models_raw[[m]]))[rownames(s), , drop = FALSE]
  terms <- rownames(s); z <- stats::qnorm(0.975)
  p_bh <- rep(NA_real_, length(terms))
  keep <- terms != "(Intercept)"
  p_bh[keep] <- stats::p.adjust(s[keep, 4], method = "BH")
  data.frame(model = m, variable = unname(fig4_term_labels[terms]), term = terms,
    n = nrow(fig4_data), remission_n = sum(fig4_data$remission), non_remission_n = sum(fig4_data$remission == 0L),
    coefficient_standardized = s[, 1], SE_standardized = s[, 2],
    OR = exp(s[, 1]), OR_CI_low = exp(s[, 1] - z * s[, 2]),
    OR_CI_high = exp(s[, 1] + z * s[, 2]), P_Wald_nominal = s[, 4],
    P_BH_within_model_exploratory = p_bh,
    unit = ifelse(terms == "(Intercept)", "Intercept: standardized predictors zero; sex code 1",
      ifelse(terms == "Gender_code2", "Code 2 vs code 1", "Per 1-SD increase")),
    coefficient_raw = r[, 1], SE_raw = r[, 2], OR_raw = exp(r[, 1]),
    OR_raw_CI_low = exp(r[, 1] - z * r[, 2]),
    OR_raw_CI_high = exp(r[, 1] + z * r[, 2]), row.names = NULL)
}))
fig4_regression_table$OR_95CI <- with(fig4_regression_table,
  sprintf("%.2f (%.2f-%.2f)", OR, OR_CI_low, OR_CI_high))
fig4_regression_table$P_display <- ifelse(fig4_regression_table$P_Wald_nominal < 0.001,
  "<0.001", sprintf("%.3f", fig4_regression_table$P_Wald_nominal))

stopifnot(fig4_config$decision_positive %in% c("remission", "non_remission"))
fig4_decision_y <- function(y) if (fig4_config$decision_positive == "remission") y else 1L - y
fig4_decision_p <- function(p) if (fig4_config$decision_positive == "remission") p else 1 - p
fig4_decision_label <- if (fig4_config$decision_positive == "remission") "remission" else "non-remission"
fig4_auc_value <- function(y, p) {
  n1 <- sum(y == 1L); n0 <- sum(y == 0L)
  if (n1 == 0L || n0 == 0L) return(NA_real_)

  (sum(rank(p, ties.method = "average")[y == 1L]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
fig4_nb <- function(y, p, thresholds) vapply(thresholds, function(t) {
  positive <- p >= t
  mean(positive & y == 1L) - mean(positive & y == 0L) * t / (1 - t)
}, numeric(1))

fig4_bootstrap_one <- function(m, i) {
  d <- fig4_data; n <- nrow(d); y <- d$remission
  p <- as.numeric(fig4_probabilities[[m]])
  th <- fig4_config$threshold_grid
  nb_app <- fig4_nb(fig4_decision_y(y), fig4_decision_p(p), th)

  set.seed(fig4_config$analysis_seed + i * 10000L)
  auc_opt <- brier_penalty <- rep(NA_real_, fig4_config$bootstrap_B)
  nb_opt <- matrix(NA_real_, fig4_config$bootstrap_B, length(th))
  warnings <- rep("", fig4_config$bootstrap_B)
  bootstrap_original_probability <- if (m == "Model_3") {
    matrix(NA_real_, n, fig4_config$bootstrap_B)
  } else NULL
  for (b in seq_len(fig4_config$bootstrap_B)) {
    index <- sample.int(n, n, replace = TRUE)
    db <- d[index, , drop = FALSE]
    if (length(unique(db$remission)) < 2L) next
    obj <- fig4_fit_safe(fig4_formulas[[m]], db)
    warnings[b] <- obj$warnings
    if (!obj$valid) next
    pb <- as.numeric(stats::predict(obj$fit, newdata = db, type = "response"))
    po <- as.numeric(stats::predict(obj$fit, newdata = d, type = "response"))
    if (any(!is.finite(c(pb, po)))) next
    if (m == "Model_3") bootstrap_original_probability[, b] <- po
    auc_opt[b] <- fig4_auc_value(db$remission, pb) - fig4_auc_value(y, po)
    brier_penalty[b] <- mean((y - po)^2) - mean((db$remission - pb)^2)
    nb_opt[b, ] <- fig4_nb(fig4_decision_y(db$remission), fig4_decision_p(pb), th) -
      fig4_nb(fig4_decision_y(y), fig4_decision_p(po), th)
  }
  good <- is.finite(auc_opt) & is.finite(brier_penalty)
  if (sum(good) < 0.9 * fig4_config$bootstrap_B) stop("Too many failed bootstrap fits in ", m)
  roc <- pROC::roc(y, p, levels = c(0, 1), direction = "<", quiet = TRUE)
  auc_ci <- as.numeric(pROC::ci.auc(roc, method = "delong"))
  null <- stats::glm(remission ~ 1, data = d, family = stats::binomial())
  lrt <- stats::anova(null, fig4_models[[m]], test = "LRT")
  list(
    performance = data.frame(model = m, n = n, remission_n = sum(y), non_remission_n = n - sum(y),
      apparent_auc = fig4_auc_value(y, p), apparent_auc_CI_low = auc_ci[1],
      apparent_auc_CI_high = auc_ci[3],
      corrected_auc = fig4_auc_value(y, p) - mean(auc_opt[good]),
      corrected_auc_CI_low = NA_real_, corrected_auc_CI_high = NA_real_,
      apparent_brier = mean((y - p)^2), corrected_brier = mean((y - p)^2) + mean(brier_penalty[good]),
      model_LRT_P = lrt[["Pr(>Chi)"]][2], bootstrap_requested = fig4_config$bootstrap_B,
      bootstrap_successful = sum(good), bootstrap_with_warning = sum(nzchar(warnings))),
    roc = roc,
    bootstrap_original_probability = bootstrap_original_probability,
    dca = data.frame(model = m, threshold = th, apparent_NB = nb_app,
      optimism_NB = colMeans(nb_opt[good, , drop = FALSE]),
      corrected_NB = nb_app - colMeans(nb_opt[good, , drop = FALSE])),
    bootstrap_audit = data.frame(model = m, iteration = seq_along(good), valid = good,
      AUC_optimism = auc_opt, Brier_penalty = brier_penalty, warning = warnings)
  )
}
fig4_validation <- setNames(lapply(seq_along(fig4_models), function(i) {
  fig4_bootstrap_one(names(fig4_models)[i], i)
}), names(fig4_models))
fig4_performance <- do.call(rbind, lapply(fig4_validation, function(x) x$performance))
fig4_dca_data <- do.call(rbind, lapply(fig4_validation, function(x) x$dca))
fig4_bootstrap_audit <- do.call(rbind, lapply(fig4_validation, function(x) x$bootstrap_audit))


# Point estimates above use the main bootstrap. Each outer sample below has its
# own inner correction; CI limits are percentiles of outer corrected AUCs.
sys.source(file.path(fig4_config$code_dir,"two_stage_bootstrap.R"),envir=environment())
fig4_ci_distributions <- list()
for(i in seq_along(fig4_models)) {
  m <- names(fig4_models)[i]
  ci <- two_stage_auc_ci(fig4_formulas[[m]],fig4_data,
    outer_B=fig4_config$ci_outer_B,inner_B=fig4_config$ci_inner_B,
    seed=20261201L+i*100000L)
  fig4_ci_distributions[[m]] <- ci$distribution
  j <- match(m,fig4_performance$model)
  fig4_performance$corrected_auc_CI_low[j] <- ci$ci[1]
  fig4_performance$corrected_auc_CI_high[j] <- ci$ci[2]
  fig4_performance$successful_outer[j] <- ci$successful_outer
  fig4_performance$minimum_successful_inner[j] <- ci$minimum_successful_inner
}
fig4_performance$dataset_kind <- "SIMULATED"
fig4_performance$run_profile <- fig4_config$run_profile
fig4_performance$ci_outer_B <- fig4_config$ci_outer_B
fig4_performance$ci_inner_B <- fig4_config$ci_inner_B
fig4_performance$apparent_AUC_95CI <- with(fig4_performance,
  sprintf("%.3f (%.3f-%.3f)",apparent_auc,apparent_auc_CI_low,apparent_auc_CI_high))
fig4_performance$corrected_AUC_95CI <- with(fig4_performance,
  sprintf("%.3f (%.3f-%.3f)",corrected_auc,corrected_auc_CI_low,corrected_auc_CI_high))

# Fixed-formula calibration curves: model-specific 5th-95th probability range.
fig4_calibration_objects <- setNames(vector("list", length(fig4_models)), names(fig4_models))
fig4_calibration_data <- do.call(rbind, lapply(seq_along(fig4_models), function(i) {
  m <- names(fig4_models)[i]
  fit <- rms::lrm(fig4_formulas[[m]], data = fig4_data, x = TRUE, y = TRUE,
                  tol = 1e-10, maxit = 100)
  stopifnot(!isTRUE(fit$fail),
    max(abs(as.numeric(stats::predict(fit, type = "fitted")) - fig4_probabilities[[m]])) < 1e-5)
  limits <- stats::quantile(fig4_probabilities[[m]], fig4_config$calibration_quantiles)
  grid <- seq(limits[1], limits[2], length.out = fig4_config$calibration_points)
  set.seed(fig4_config$calibration_seed + i * 10000L)
  cal <- rms::calibrate(fit, method = "boot", B = fig4_config$bootstrap_B,
    predy = grid, bw = FALSE, smoother = "lowess", pr = FALSE)
  fig4_calibration_objects[[m]] <<- cal
  stopifnot(all(c("predy", "calibrated.orig", "calibrated.corrected", "n") %in% colnames(cal)))
  data.frame(model = m, predicted = cal[, "predy"], apparent = cal[, "calibrated.orig"],
    corrected = cal[, "calibrated.corrected"], successful_resamples = cal[, "n"], row.names = NULL)
}))


# Original figure styles with simulated inputs.
data97 <- data.frame(
  Remission = fig4_data_raw$remission, post.ISSI.2 = fig4_data_raw$post_ISSI2,
  pre.BMI = fig4_data_raw$baseline_BMI, Age = fig4_data_raw$Age,
  Gender = factor(fig4_data_raw$Gender_code2, levels = 0:1,
                  labels = c("Code 1", "Code 2")),
  pre.HbA1c = fig4_data_raw$baseline_HbA1c,
  pre.hsa.miR.502.3p = fig4_data_raw$pre_miR_502_3p
)
formula_clinic <- Remission ~ post.ISSI.2 + pre.BMI + Age + Gender + pre.HbA1c
formula_miR <- Remission ~ pre.hsa.miR.502.3p
formula_combined <- Remission ~ post.ISSI.2 + pre.BMI + Age + Gender + pre.HbA1c + pre.hsa.miR.502.3p
model_clinic <- stats::glm(formula_clinic, data = data97, family = stats::binomial())
model_miR <- stats::glm(formula_miR, data = data97, family = stats::binomial())
model <- stats::glm(formula_combined, data = data97, family = stats::binomial())
stopifnot(
  max(abs(stats::predict(model_clinic, type = "response") - fig4_probabilities$Model_1)) < 1e-8,
  max(abs(stats::predict(model_miR, type = "response") - fig4_probabilities$Model_2)) < 1e-8,
  max(abs(stats::predict(model, type = "response") - fig4_probabilities$Model_3)) < 1e-8
)
train_merged_data <- data97
model_rms <- model
fig4_original_font <- theme(
  text = element_text(size = 9, family = fig4_config$font_family),
  axis.text = element_text(size = 8), axis.title = element_text(size = 9),
  legend.text = element_text(size = 8), legend.title = element_text(size = 9),
  strip.text = element_text(size = 9), plot.title = element_text(size = 9),
  plot.tag = element_blank()
)
fig4_original_base_par <- function() {

  if (.Platform$OS.type == "windows" && names(grDevices::dev.cur()) == "windows") {
    grDevices::windowsFonts(Arial = grDevices::windowsFont("Arial"))
  }
  graphics::par(family = fig4_config$font_family, ps = 10,
                cex = 1, cex.axis = 0.8, cex.lab = 0.9, cex.main = 0.9)
}

roc_clinic <- fig4_validation$Model_1$roc
roc_miR <- fig4_validation$Model_2$roc
roc_model <- fig4_validation$Model_3$roc
fig4_roc_for_display <- function(r) {
  if (!isTRUE(fig4_config$roc_smooth_display)) return(r)
  pROC::smooth(r, method = fig4_config$roc_smooth_method,
    n = fig4_config$roc_smooth_n, reuse.auc = FALSE, reuse.ci = FALSE)
}
roc_clinic_display <- fig4_roc_for_display(roc_clinic)
roc_miR_display <- fig4_roc_for_display(roc_miR)
roc_model_display <- fig4_roc_for_display(roc_model)
roc_clinic_df <- data.frame(fpr = roc_clinic_display$specificities, tpr = roc_clinic_display$sensitivities, model = "Clinic")
roc_miR_df <- data.frame(fpr = roc_miR_display$specificities, tpr = roc_miR_display$sensitivities, model = "miR")
roc_model_df <- data.frame(fpr = roc_model_display$specificities, tpr = roc_model_display$sensitivities, model = "Model")
roc_df <- rbind(roc_clinic_df, roc_miR_df, roc_model_df)
auc_clinic <- as.numeric(pROC::auc(roc_clinic))
auc_miR <- as.numeric(pROC::auc(roc_miR))
auc_model <- as.numeric(pROC::auc(roc_model))
ci_clinic <- pROC::ci.auc(roc_clinic, method = "delong")
ci_miR <- pROC::ci.auc(roc_miR, method = "delong")
ci_model <- pROC::ci.auc(roc_model, method = "delong")
fig4_roc_display_audit <- data.frame(
  model = c("Model_1", "Model_2", "Model_3"),
  empirical_apparent_AUC = c(auc_clinic, auc_miR, auc_model),
  displayed_curve_AUC = c(as.numeric(pROC::auc(roc_clinic_display)),
    as.numeric(pROC::auc(roc_miR_display)), as.numeric(pROC::auc(roc_model_display))),
  smoothing = if (isTRUE(fig4_config$roc_smooth_display)) fig4_config$roc_smooth_method else "none"
)
fig4_roc_caption_note <- if (isTRUE(fig4_config$roc_smooth_display)) {
  paste("ROC curves are displayed with binormal smoothing; the annotated AUCs",
        "are empirical apparent AUCs calculated from the original predictions.",
        "Optimism-corrected AUCs are reported separately.")
} else "ROC curves and annotated AUCs are empirical apparent estimates."
fig4_original_text_mm <- 9 / (72.27 / 25.4)
p_fig4_roc <- ggplot(roc_df, aes(x = 1 - fpr, y = tpr, color = model)) +
  geom_line(linewidth = 1) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray") +
  annotate("text", x = 0.43, y = 0.35, label = paste0("Empirical AUC - Model 1 = ", round(auc_clinic, 3)), color = "#377DB8", size = fig4_original_text_mm, hjust = 0) +
  annotate("text", x = 0.43, y = 0.25, label = paste0("Empirical AUC - Model 2 = ", round(auc_miR, 3)), color = "#4DAE49", size = fig4_original_text_mm, hjust = 0) +
  annotate("text", x = 0.43, y = 0.15, label = paste0("Empirical AUC - Model 3 = ", round(auc_model, 3)), color = "#E31A1C", size = fig4_original_text_mm, hjust = 0) +
  labs(x = "False Positive Rate", y = "True Positive Rate", title = "ROC Curves Comparison") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 9),
        axis.title.x = element_text(size = 9), axis.title.y = element_text(size = 9),
        legend.title = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1)) +
  scale_color_manual(values = c("Clinic" = "#377DB8", "miR" = "#4DAE49", "Model" = "#E31A1C")) +
  guides(color = "none") + fig4_original_font

xb <- riskRegression::Score(
  list("Clinical Factor Model" = model_clinic, "miR Model" = model_miR,
       "Combined Model" = model),
  formula = Remission ~ 1, null.model = FALSE, conf.int = TRUE,
  plots = c("calibration", "ROC"), metrics = c("auc", "brier"),
  B = 1000, M = 10, data = data97, split.method = "none"
)
fig4_calibration_name_map <- c("Clinical Factor Model" = "Model_1",
                              "miR Model" = "Model_2", "Combined Model" = "Model_3")
plot_fig4_calibration_apparent <- function() {
  oldpar <- fig4_original_base_par()
  on.exit(graphics::par(oldpar), add = TRUE)
  graphics::par(mar = c(5, 4, 4, 2) + 0.1)
  riskRegression::plotCalibration(xb, cex = 0.8)
}

plot_fig4_calibration <- function() {
  oldpar <- fig4_original_base_par()
  on.exit(graphics::par(oldpar), add = TRUE)
  graphics::par(mar = c(5, 4, 4, 2) + 0.1)
  frame <- riskRegression::plotCalibration(xb, cex = 0.8,
    lines.type = "n", auc.in.legend = FALSE, brier.in.legend = FALSE)
  for (i in seq_along(frame$plotFrames)) {
    m <- unname(fig4_calibration_name_map[names(frame$plotFrames)[i]])
    if (is.na(m)) stop("Unrecognized calibration model label.")
    cd <- fig4_calibration_data[fig4_calibration_data$model == m, ]
    graphics::lines(cd$predicted, cd$corrected,
      col = frame$col[i], lwd = frame$lwd[i], lty = frame$lty[i])
  }
  invisible(frame)
}
y <- data97$Remission
pr_clinic <- stats::predict(model_clinic, type = "response")
pr_miR <- stats::predict(model_miR, type = "response")
pr <- stats::predict(model, type = "response")
df_c <- data.frame(outcomes = y, predictions = pr_clinic,
                   model_name = rep("model_clinical", length.out = nrow(data97)))
df_m <- data.frame(outcomes = y, predictions = pr_miR,
                   model_name = rep("model_miR", length.out = nrow(data97)))
df <- data.frame(outcomes = y, predictions = pr,
                 model_name = rep("model", length.out = nrow(data97)))
multi_model_dataset <- rbind(df_c, df_m, df)
plot_fig4_calibration_runway <- function() {

  ggplot(multi_model_dataset,aes(predictions,outcomes,colour=model_name)) +
    geom_smooth(method="loess",se=FALSE,linewidth=0.6) +
    geom_abline(slope=1,intercept=0,linetype="dashed",colour="grey") +
    labs(x="Predicted remission probability",y="Observed remission") +
    theme_minimal() + fig4_original_font
}

fig4_set_threshold_line_alpha <- function(p, alpha = 0.4) {
  stopifnot(length(alpha) == 1L, is.finite(alpha), alpha >= 0, alpha <= 1)

  if (inherits(p, "ggplot")) {
    for (i in seq_along(p$layers)) {
      layer <- p$layers[[i]]
      if (inherits(layer$geom, "GeomLine")) {
        p$layers[[i]] <- ggplot2::ggproto(NULL, layer,
          aes_params = utils::modifyList(layer$aes_params, list(alpha = alpha)))
      }
    }
  }
  if (inherits(p, "patchwork") && length(p$patches$plots)) {
    p$patches$plots <- lapply(p$patches$plots, fig4_set_threshold_line_alpha, alpha = alpha)
  }
  p
}

# Transparent CRAN-only threshold plot; no non-CRAN runway dependency.
# Wilson intervals are conditional apparent proportion intervals, not internal
# validation intervals. Undefined denominators remain NA.
fig4_wilson <- function(k, n) {
  if (n == 0) return(c(NA_real_, NA_real_))
  z <- stats::qnorm(0.975); p <- k / n
  a <- (p + z^2 / (2*n)) / (1 + z^2/n)
  b <- z * sqrt(p*(1-p)/n + z^2/(4*n^2)) / (1 + z^2/n)
  c(a-b, a+b)
}
fig4_threshold_data <- do.call(rbind, lapply(names(fig4_models), function(m) {
  y <- fig4_data$remission; p <- fig4_probabilities[[m]]
  do.call(rbind, lapply(fig4_config$threshold_grid, function(t) {
    pos <- p >= t; tp <- sum(pos & y==1); fp <- sum(pos & y==0)
    tn <- sum(!pos & y==0); fn <- sum(!pos & y==1)
    k <- c(tp,tn,tp,tn); n <- c(tp+fn,tn+fp,tp+fp,tn+fn)
    ci <- t(vapply(seq_along(k), function(i) fig4_wilson(k[i],n[i]), numeric(2)))
    data.frame(model=m, threshold=t,
      metric=c("Sensitivity","Specificity","PPV","NPV"),
      estimate=ifelse(n>0,k/n,NA_real_), low=ci[,1], high=ci[,2])
  }))
}))
fig4_threshold_data$metric <- factor(fig4_threshold_data$metric,
  levels=c("Sensitivity","Specificity","PPV","NPV"))
make_fig4_threshold <- function() {
  p <- ggplot(fig4_threshold_data, aes(threshold,100*estimate,
      colour=model,fill=model,ymin=100*low,ymax=100*high)) +
    geom_ribbon(alpha=1/3,colour=NA,na.rm=TRUE) +
    geom_line(linewidth=1,alpha=fig4_config$threshold_line_alpha,na.rm=TRUE) +
    facet_grid(metric~.) + theme_bw() + coord_cartesian(xlim=c(0,1)) +
    labs(x="Threshold",y="Apparent performance (%)") +
    scale_colour_manual(values=fig4_colours,labels=c("Model 1","Model 2","Model 3"),name="Models") +
    scale_fill_manual(values=fig4_colours,labels=c("Model 1","Model 2","Model 3"),name="Models") +
    fig4_original_font
  density_data <- do.call(rbind,lapply(names(fig4_models),function(m)
    data.frame(prediction=fig4_probabilities[[m]],model=m)))
  d <- ggplot(density_data,aes(prediction,colour=model,fill=model)) +
    geom_density(alpha=1/3,linewidth=0.4) +
    scale_colour_manual(values=fig4_colours) + scale_fill_manual(values=fig4_colours) +
    coord_cartesian(xlim=c(0,1)) + theme_void() + theme(legend.position="none")
  patchwork::wrap_plots(list(p,d),ncol=1,heights=c(10,1))
}

fig4_decision_label <- if (fig4_config$decision_positive == "remission") "remission" else "non-remission"
fig4_decision_data <- data.frame(decision_event = fig4_decision_y(data97$Remission))
fig4_decision_objects <- setNames(lapply(seq_along(fig4_models), function(i) {
  m <- names(fig4_models)[i]
  d <- fig4_decision_data
  d$predicted_risk <- fig4_decision_p(fig4_probabilities[[m]])
  set.seed(20261207L + i * 1000L)
  rmda::decision_curve(decision_event ~ predicted_risk, data = d,
    family = stats::binomial(link = "logit"), fitted.risk = TRUE,
    thresholds = fig4_config$threshold_grid,
    confidence.intervals = 0.95, bootstraps = 1000L, study.design = "cohort")
}), names(fig4_models))
model_all_apparent <- unname(fig4_decision_objects)
model_DCA <- fig4_decision_objects$Model_3

model_all <- unname(lapply(names(fig4_models), function(m) {
  obj <- fig4_decision_objects[[m]]
  dd <- obj$derived.data
  own <- !dd$model %in% c("All", "None")
  correct <- fig4_dca_data[fig4_dca_data$model == m, ]
  j <- match(round(dd$thresholds[own], 10), round(correct$threshold, 10))
  stopifnot(!anyNA(j))
  rho <- mean(fig4_decision_y(data97$Remission))
  dd$NB[own] <- correct$corrected_NB[j]
  dd$sNB[own] <- correct$corrected_NB[j] / rho
  obj$derived.data <- dd
  obj$confidence.intervals <- "none"
  obj
}))
plot_fig4_dca <- function() {
  oldpar <- fig4_original_base_par()
  on.exit(graphics::par(oldpar), add = TRUE)
  rmda::plot_decision_curve(model_all,
    curve.names = c("Model 1", "Model 2", "Model 3"),
    xlim = c(0, 0.8), cost.benefit.axis = FALSE,
    col = c("#377DB8", "#4DAE49", "#E31A1C"),
    confidence.intervals = FALSE, lwd = 1.25, standardize = TRUE,
    xlab = paste("Threshold for predicted", fig4_decision_label))
}

plot_fig4_dca_apparent <- function() {
  oldpar <- fig4_original_base_par()
  on.exit(graphics::par(oldpar), add = TRUE)
  rmda::plot_decision_curve(model_all_apparent,
    curve.names = c("model_Clinical Factor", "model_miR", "model_Combined"),
    xlim = c(0, 0.8), cost.benefit.axis = FALSE,
    col = c("#377DB8", "#4DAE49", "#E31A1C"),
    confidence.intervals = FALSE, lwd = 2, standardize = TRUE,
    xlab = paste("Threshold for predicted", fig4_decision_label))
}
plot_fig4_clinical_impact <- function() {
  oldpar <- fig4_original_base_par()
  on.exit(graphics::par(oldpar), add = TRUE)
  rmda::plot_clinical_impact(model_DCA, population.size = nrow(data97),
    cost.benefit.axis = TRUE, n.cost.benefits = 8,
    col = c("#BC3C29FF", "#3A5FCD"), confidence.intervals = TRUE,
    xlab = paste("Threshold for predicted", fig4_decision_label))
}

plot_fig4_nomogram <- function() {
  oldpar <- fig4_original_base_par()
  on.exit(graphics::par(oldpar), add = TRUE)
  # regplot 1.1 unconditionally closes the active device on its first draw.
  # A call-local environment protects the explicitly opened export device and
  # skips the redundant initial blank plot; graphics::plot.default still draws
  # the actual nomogram normally.
  # No package namespace, statistical result, or global dev.off function is changed.
  regplot_export <- regplot::regplot
  export_environment <- new.env(parent = environment(regplot_export))
  export_environment$dev.off <- function(...) invisible(NULL)
  export_environment$plot.new <- function(...) invisible(NULL)
  environment(regplot_export) <- export_environment
  regplot_export(model_rms,
    observation = NULL,
    center = TRUE, title = "Nomogram", points = TRUE, odds = FALSE,
    showP = TRUE, rank = "sd", clickable = FALSE,
    cexvars = 0.9, cexcats = 0.9, cexscales = 0.9)
}

plot_fig4_bootstrap_cloud <- function() {
  oldpar <- fig4_original_base_par()
  on.exit(graphics::par(oldpar), add = TRUE)
  probs <- fig4_validation$Model_3$bootstrap_original_probability
  valid <- which(colSums(is.finite(probs)) == nrow(data97))
  if (!length(valid)) stop("No valid bootstrap refits.")
  roc_boot <- lapply(valid, function(b) pROC::roc(
    data97$Remission, probs[, b], levels = c(0, 1), direction = "<", quiet = TRUE))
  roc_mean <- roc_model
  graphics::plot(roc_boot[[1]], type = "n", main = "Bootstrap ROC Curve",
    xlab = "False Positive Rate", ylab = "True Positive Rate", legacy.axes = TRUE)
  for (i in seq_along(roc_boot)) graphics::lines(
    roc_boot[[i]], col = grDevices::adjustcolor("grey", alpha.f = 0.2))
  graphics::lines(roc_mean, col = "chartreuse4", lwd = 3)
  legend_text <- c("Bootstrap refits (stability)",
    paste("Apparent ROC (AUC =", round(auc_model, 3), ")"))
  graphics::legend(x = 0.6, y = 0.3, legend = legend_text,
    col = c("grey", "chartreuse4"), lwd = c(3, 3), bty = "n", cex = 0.8)
}

# Export helpers are called explicitly by run_demo.R.
# Study-patient counts are not hard-coded into generated tables.
fig4_notes <- data.frame(item=c("Dataset","Profile","Model 1","Model 2","Model 3",
  "Inference","Internal validation","AUC CI","Calibration","DCA","Threshold",
  "ROC display","Cloud","Limitations"),
  note=c("SIMULATED DATA ONLY; no study records or study-fitted parameters.",
    fig4_config$run_profile,
    "Post-SIIT ISSI-2 + baseline BMI + age + sex + baseline HbA1c; no weight.",
    "Baseline miR-502-3p alone.","Model 1 + baseline miR-502-3p.",
    "Full-data Wald intervals and nominal two-sided P; OR per SD. BH supplementary only.",
    paste("Harrell optimism correction; main bootstrap B=",fig4_config$bootstrap_B),
    paste("Two-stage percentile interval; outer/inner=",fig4_config$ci_outer_B,fig4_config$ci_inner_B),
    "rms::calibrate with fixed formulas; apparent native plot provided separately.",
    "Bootstrap-corrected standardized net benefit; remission positive; unspecified action, exploratory.",
    "Conditional apparent proportion intervals using Wilson; not model-validation intervals.",
    fig4_roc_caption_note,
    "Gray: bootstrap refits evaluated on original input. Green: empirical apparent ROC. No corrected ROC band.",
    "Fixed formulas do not repeat historical clinical/miRNA selection; no external validation."))
fig4_regression_table$dataset_kind <- "SIMULATED"
fig4_xlsx_sheets <- c(
  setNames(lapply(names(fig4_models),function(m)
    fig4_regression_table[fig4_regression_table$model==m,,drop=FALSE]),
    paste0(names(fig4_models),"_LR")),
  list(Performance=fig4_performance,Scaling=fig4_scaling,Notes=fig4_notes,
    Calibration=fig4_calibration_data,DCA=fig4_dca_data,Threshold=fig4_threshold_data,
    ROC_display=fig4_roc_display_audit,Bootstrap_audit=fig4_bootstrap_audit))
save_fig4_xlsx <- function(filename) {
  if(file.exists(filename)) stop("Choose a new filename; existing workbook preserved.")
  wb <- openxlsx::createWorkbook()
  for(nm in names(fig4_xlsx_sheets)) {
    openxlsx::addWorksheet(wb,nm)
    openxlsx::writeDataTable(wb,nm,fig4_xlsx_sheets[[nm]])
    openxlsx::freezePane(wb,nm,firstRow=TRUE)
    openxlsx::setColWidths(wb,nm,cols=seq_len(ncol(fig4_xlsx_sheets[[nm]])),widths=19)
  }
  openxlsx::saveWorkbook(wb,filename,overwrite=FALSE)
  invisible(filename)
}
save_fig4_original_pdf <- function(filename,draw,width_mm=80,height_mm=80) {
  stopifnot(width_mm %in% c(80,170),height_mm<=210)
  grDevices::cairo_pdf(filename,width=width_mm/25.4,height=height_mm/25.4,
    family=fig4_config$font_family,pointsize=10)
  on.exit(grDevices::dev.off(),add=TRUE)
  draw()
  invisible(filename)
}

