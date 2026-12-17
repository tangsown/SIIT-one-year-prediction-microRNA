# Run from RStudio or: Rscript run_demo.R --quick
# Without --quick the full resampling settings are used.
if (.Platform$OS.type == "windows") {
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "English_United States.utf8")))
}
find_code_dir <- function() {
  a <- grep("^--file=", commandArgs(), value = TRUE)
  candidates <- getwd()
  if (length(a)) candidates <- c(dirname(sub("^--file=", "", a[1])), candidates)
  for (fr in sys.frames()) if (!is.null(fr$ofile)) candidates <- c(dirname(fr$ofile), candidates)
  for (p in candidates) if (file.exists(file.path(p, "generate_simulated_data.R"))) {
    return(normalizePath(p, winslash = "/", mustWork = TRUE))
  }
  stop("Set the working directory to the extracted code folder.")
}
code_dir <- find_code_dir()
run_fig4_demo <- function(quick = FALSE, export_figures = TRUE,
                          output_dir = NULL) {
  # Some plotting packages query a device while constructing plot objects.
  # Use a null default device so this cannot create an unlabelled Rplots.pdf.
  # Explicit Cairo exports below are unaffected; pre-existing user devices stay open.
  previous_devices <- grDevices::dev.list()
  previous_options <- options(device = function(...) grDevices::pdf(file = NULL, ...))
  on.exit({
    new_devices <- setdiff(grDevices::dev.list(), previous_devices)
    for (id in new_devices) grDevices::dev.off(id)
    options(previous_options)
  }, add = TRUE)
  profile <- if (quick) "QUICK" else "FULL"
  if (is.null(output_dir)) output_dir <- file.path(code_dir, "output", paste0("SIMULATED_", profile))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  e <- new.env(parent = globalenv())
  sys.source(file.path(code_dir, "generate_simulated_data.R"), envir = e)
  simulated <- e$generate_simulated_data()
  input_file <- file.path(output_dir, "SIMULATED_input_97.csv")
  utils::write.csv(simulated, input_file, row.names = FALSE)
  e$fig4_public_config <- list(code_dir = code_dir, data_file = input_file, output_dir = output_dir,
    bootstrap_B = if (quick) 100L else 1000L,
    ci_outer_B = if (quick) 100L else 2000L,
    ci_inner_B = if (quick) 30L else 100L,
    run_profile = profile, dataset_kind = "SIMULATED")
  sys.source(file.path(code_dir, "fig4_models_1_3.R"), envir = e)
  e$save_fig4_xlsx(file.path(output_dir, "SIMULATED_Model1_3_results.xlsx"))
  utils::write.csv(e$fig4_performance, file.path(output_dir, "SIMULATED_performance.csv"), row.names = FALSE)
  utils::write.csv(e$fig4_regression_table, file.path(output_dir, "SIMULATED_regression.csv"), row.names = FALSE)
  utils::write.csv(e$fig4_bootstrap_audit, file.path(output_dir, "SIMULATED_bootstrap_audit.csv"), row.names = FALSE)
  for (m in names(e$fig4_ci_distributions)) utils::write.csv(e$fig4_ci_distributions[[m]],
    file.path(output_dir, paste0("SIMULATED_", m, "_two_stage_distribution.csv")), row.names = FALSE)
  writeLines(capture.output(utils::sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
  writeLines(c("SIMULATED DATA ONLY - these are not study results.",
    paste("Profile:", profile), paste("Main bootstrap:", e$fig4_config$bootstrap_B),
    paste("Outer/inner bootstrap:", e$fig4_config$ci_outer_B, e$fig4_config$ci_inner_B),
    "Quick mode is a code-execution check, not a manuscript analysis.",
    "No original participant data were accessed."), file.path(output_dir, "SIMULATED_README.txt"))
  if (isTRUE(export_figures)) {
    e$save_fig4_original_pdf(file.path(output_dir, "SIMULATED_ROC.pdf"),
      function() print(e$p_fig4_roc), 170, 100)
    e$save_fig4_original_pdf(file.path(output_dir, "SIMULATED_Calibration_corrected.pdf"),
      e$plot_fig4_calibration, 80, 85)
    e$save_fig4_original_pdf(file.path(output_dir, "SIMULATED_Calibration_apparent.pdf"),
      e$plot_fig4_calibration_apparent, 80, 85)
    e$save_fig4_original_pdf(file.path(output_dir, "SIMULATED_Threshold.pdf"),
      function() print(e$make_fig4_threshold()), 170, 170)
    e$save_fig4_original_pdf(file.path(output_dir, "SIMULATED_DCA_corrected.pdf"), e$plot_fig4_dca, 80, 85)
    e$save_fig4_original_pdf(file.path(output_dir, "SIMULATED_Clinical_impact.pdf"), e$plot_fig4_clinical_impact, 80, 85)
    e$save_fig4_original_pdf(file.path(output_dir, "SIMULATED_Nomogram.pdf"), e$plot_fig4_nomogram, 170, 110)
    e$save_fig4_original_pdf(file.path(output_dir, "SIMULATED_Bootstrap_stability.pdf"),
      e$plot_fig4_bootstrap_cloud, 80, 85)
  }
  message("Completed ", profile, " demonstration using simulated data only: ", output_dir)
  invisible(e)
}
# Source only defines run_fig4_demo(). It does not run the analysis automatically.
# result <- run_fig4_demo(quick = TRUE)
# result <- run_fig4_demo(quick = FALSE) # full resampling; takes longer

if (sys.nframe() == 0L) {
  a <- commandArgs(trailingOnly = TRUE)
  unknown <- setdiff(a, c("--quick", "--no-figures"))
  if (length(unknown)) stop("Unknown options: ", paste(unknown, collapse = ", "))
  run_fig4_demo(quick = "--quick" %in% a, export_figures = !"--no-figures" %in% a)
}

