# Verification record

Date: 13 December 2026.

All checks below used the independent simulated-data generator. No individual-level study data were used to test this public package.

- All five R source files parsed successfully.
- A quick demonstration was executed in a separate extracted-code directory with no access through the scripts to the original project input files.
- Windows execution from a directory with non-ASCII characters was checked.
- The quick mode completed the three logistic models, coefficient/OR/P-value tables, optimism correction, two-stage AUC intervals, calibration, XLSX/CSV exports and individual figure exports.
- All eight demonstration PDF files were checked to contain a readable page with graphical text. The nomogram export was additionally checked after protecting the export device from the native `regplot` device-closing behaviour.
- The full numerical configuration was executed: 1000 main bootstrap samples per model; 2000 outer samples per model, each with 100 successful inner samples. All three models completed all requested main and outer replicates.
- Full-settings numerical testing and quick-settings figure testing are distinct checks; a complete 2000-by-100 figure-producing run was not required because the plotting inputs and code paths are shared.
- Explicit package-version information is in `TESTED_ENVIRONMENT.csv`. This is not a test of installing every dependency from scratch on every operating system.
- The submission archive is restricted to an explicit source/documentation file list. No generated participant rows, numerical result tables, PDFs, fitted-model files, personal drive paths, private workbook references or credentials are included.
- Source-file checksums are provided in `MANIFEST.sha256`.

These are software-execution and packaging checks. They do not verify the original participant data, the manuscript's numerical results, external model performance or clinical applicability.
