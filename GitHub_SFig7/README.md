# Supplementary Figure 7 | Public human miRNA datasets

The standalone R script analyzes hsa-miR-502-3p in peripheral blood (S7a) and human islets (S7f). These are exploratory expression comparisons. No SIIT participants, mouse experiments (S7b-e), or remission model predictions enter the analyses.

## Run from this directory

Tested with R 4.5.0, limma 3.66.0 and sva 3.58.0. Install missing packages once in R.

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("limma", "sva"))
```

```sh
Rscript --vanilla SFig7_GEO.R
```

The default command retrieves missing files from NCBI GEO in `geo_input/` and writes tables, analysis PDFs and session information to `results/`. Existing inputs are reused. To run offline with the four compressed files listed in [reference/input_manifest.csv](reference/input_manifest.csv), use the following command.

```sh
Rscript --vanilla SFig7_GEO.R geo_input results --offline
```

The input and output arguments can also point to other directories. Rerunning replaces matching files in the output directory. The reference folder records selected results from an offline run. It is never read by the analysis. The PDFs show the analysis and sample sizes without the full manuscript layout.

## S7a | Peripheral blood

[GSE21321](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE21321) on GPL10322 contains 10 healthy controls, 7 participants with impaired fasting glucose (IFG) and 9 with type 2 diabetes (T2D). The script reads expression from the series matrix and uses the corresponding probe table for annotation. It verifies sample order, applies log2(x + 1) and quantile normalization across all 26 arrays, then averages same-name spots (four for the target). Separate two-sided limma moderated tests compare T2D with healthy controls and with both non-diabetic groups combined. Positive log2FC indicates higher expression in T2D. Each contrast has its own Benjamini-Hochberg correction across 1,395 aggregated features. The plot reports nominal P values. Welch and Wilcoxon results are sensitivity checks.

## S7f | Human islets

[GSE52314](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52314) contributes four T2D and three control samples. [GSE196797](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE196797) contributes two T2D and four control samples. The script maps the latter six small-RNA columns by name using the GPL16791 sample titles. It preserves the first identifier of comma-delimited families in GSE52314 and sums normalized rows with the same harmonized identifier within each GSE196797 sample. These rules reproduce the archived 463-feature matrix to its stored precision. Source units are RPM and deposited DESeq-normalized abundance, respectively. Parametric ComBat adjusts for dataset without group covariates. Cross-study differences may remain.

- `S7f_all_samples.pdf` uses all 13 samples for centered, SD-scaled PCA and the expression comparison.
- `S7f_figure_match.pdf` reproduces the supplied figure's analytical choices. The uncentered, RMS-scaled PCA includes all 13 samples. Its axis percentages reflect uncentered sums of squares. Only the expression comparison omits CTL1. This is a sensitivity analysis. No quality-based exclusion criterion is inferred from PCA.
- `S7f_expression.csv` links sample labels to source columns. Both tests use the same ComBat fit on all 13 samples. Fold change is the ratio of arithmetic means (T2D/control). The figure reports the two-sided equal-variance unpaired t-test. Welch and Wilcoxon tests are also provided. All islet P values are nominal.

## Verification

The reference run used cached GEO files. Check `reference/sessionInfo.txt` for the software environment and the manifest for source URLs and MD5 hashes. PCA axis signs may flip across platforms. The full-sample and reduced-sample rows are labeled separately in `S7f_comparisons.csv`.
