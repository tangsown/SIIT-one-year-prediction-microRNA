# Fig. 4: Models 1-3 - reviewer code package

**SIMULATED DATA ONLY.** This package contains no individual-level study data, identifiers, archived study predictions, fitted study models, or study-derived simulation parameters. It permits inspection and execution of the analysis workflow. It does **not** reproduce or verify the numerical results reported in the manuscript.

## Scope and model definitions

The study workflow develops the models using all 97 participants, with remission at one year coded as 1 and non-remission as 0. No 70:30 split is used in this version.

| Model | Fixed predictors |
|---|---|
| Model 1 | Post-SIIT ISSI-2 + baseline BMI + age + sex + baseline HbA1c |
| Model 2 | Baseline miR-502-3p alone |
| Model 3 | Model 1 + baseline miR-502-3p |

Weight and uric acid are not included. Models 1 and 2 are each nested within Model 3; Models 1 and 2 are not nested within each other. Models 1 and 3 contain a post-treatment measurement and therefore describe post-SIIT prediction, not pretreatment risk stratification.

## Files

- `generate_simulated_data.R`: generates 97 entirely simulated observations from explicit, illustrative distributions and a Bernoulli outcome model. It does not read study data. The simulated remission count is random, not forced to match the study event count.
- `fig4_models_1_3.R`: input validation, scaling, fixed-formula logistic models, regression tables, bootstrap optimism correction, calibration and plotting functions. It does not automatically display or export figures.
- `two_stage_bootstrap.R`: nested resampling for percentile confidence intervals of optimism-corrected AUCs.
- `run_demo.R`: runs the synthetic demonstration, writes CSV/XLSX tables and, unless disabled, individual PDF panels.
- `install_dependencies.R`: explicit installation of missing CRAN dependencies; nothing is installed automatically by the analysis.
- `data_dictionary.csv`: schema and time point of each input variable; it contains no participant rows.
- `DATA_AND_CODE_AVAILABILITY.md`: submission-ready wording for this portion of the study.

## Installation and execution

Extract the ZIP and set the working directory to this folder. Use R 4.5.0 or a compatible version supporting the listed packages. The tested versions are recorded in `TESTED_ENVIRONMENT.csv`; this is a version record, not a complete dependency lockfile. CRAN dependencies are `ggplot2`, `pROC`, `rms`, `riskRegression`, `rmda`, `regplot`, `patchwork` and `openxlsx`.

Install dependencies explicitly if necessary:

```r
source("install_dependencies.R")
```

Start with the quick code-execution check:

```bash
Rscript run_demo.R --quick
```

Use the full resampling configuration:

```bash
Rscript run_demo.R
```

To execute all numerical analyses without exporting PDFs:

```bash
Rscript run_demo.R --quick --no-figures
```

From RStudio:

```r
source("run_demo.R")
result <- run_fig4_demo(quick = TRUE)
result$fig4_performance
result$fig4_regression_table
```

All generated files are placed under `output/SIMULATED_QUICK` or `output/SIMULATED_FULL` and labelled as simulated. Source files alone do not create results. To repeat a run without overwriting an existing workbook, choose a fresh directory:

```r
result <- run_fig4_demo(quick = TRUE, output_dir = "output/SIMULATED_repeat")
```

No browser, password, private folder, patient workbook or archived study result is required. The synthetic CSV is generated locally when the demo runs; it is not a disguised or permuted version of the study cohort.

## Resampling and statistical reporting

| Procedure | Quick execution check | Full configuration |
|---|---:|---:|
| Harrell optimism correction | 100 bootstrap samples | 1000 bootstrap samples |
| Calibration correction | 100 bootstrap samples | 1000 bootstrap samples |
| Corrected-AUC CI: outer resamples | 100 | 2000 |
| Corrected-AUC CI: inner resamples per outer sample | 30 | 100 |

Quick settings are deliberately smaller and must not be cited as the manuscript analysis. Full two-stage calculations require approximately 600,000 inner logistic fits across the three models, in addition to other fits; execution time depends on the system. Invalid or nonconverged fits are recorded. A minimum success proportion is required, and valid results are not selectively chosen for high performance.

All continuous predictors are standardized using the input dataset mean and sample SD. Logistic regression is unpenalized and includes all listed predictors. ORs are per 1-SD increase; sex is code 2 versus code 1. Wald OR intervals and nominal two-sided P values are full-development-data inference. Within-model BH values are supplementary, and do not account for historical predictor selection. Raw-unit coefficients and scaling constants are also exported.

Apparent AUC is empirical, with a DeLong interval and fixed outcome direction. In each main bootstrap replicate, the same refitted model is evaluated on its bootstrap training sample and on the original input dataset. Their AUC difference estimates optimism. The mean optimism is subtracted from apparent AUC. Brier scores and threshold-specific net benefit are corrected analogously, with the loss direction handled explicitly.

The confidence interval uses the two-stage percentile approach: each outer sample is treated as a development dataset, with its own inner bootstrap optimism correction. The 2.5th and 97.5th percentiles of the outer corrected-AUC estimates are the reported limits. The point estimate uses the separate main bootstrap with the larger number of replicates. See [Noma et al., Statistics in Medicine, 2021](https://doi.org/10.1002/sim.9148).

Predictor formulas are fixed during this rerun. This resampling **does not reconstruct all historical clinical-variable or miRNA selection steps**. The study estimates remain conditional on those choices and may remain optimistic. Internal validation is not external validation.

## Plot interpretation and implementation differences

The blue/green/red model colours and the original ROC, calibration, DCA, impact and nomogram styles are retained. Font and output dimensions are configured for readable figure panels. No panel tags or combined main-figure layout are added.

- ROC display uses binormal smoothing by default. Annotations explicitly report **empirical apparent AUCs**; the area under the smoothed curve is recorded separately. Corrected AUCs are scalar performance estimates, not areas assigned to an arbitrary green curve.
- The main calibration PDF uses the native `riskRegression` plot frame with true `rms::calibrate` optimism-corrected curves. The apparent calibration PDF is labelled separately. Passing `B=1000` to `Score` alone is not described as optimism correction.
- The threshold figure uses explicit confusion counts and Wilson 95% proportion intervals, implemented with CRAN packages. This replaces the non-CRAN `runway` plotting dependency while retaining the four-metric and prediction-density structure. Threshold lines have alpha 0.4. Undefined PPV/NPV denominators remain missing; intervals are conditional apparent proportion intervals, not corrected model-performance intervals.
- The DCA PDF shows corrected standardized net benefit. The positive event is remission. A clinical action has not been specified; the decision analysis is exploratory and does not establish clinical benefit. The all/none reference lines follow the actual `rmda` output.
- The impact curve is apparent, with counts per 97 similar simulated observations; its native intervals are conditional on fitted risks.
- The nomogram uses all six Model 3 predictors, without automatic coefficient shrinkage. No actual patient's covariate profile is highlighted. A call-local wrapper prevents `regplot` 1.1 from closing the export device; it does not alter the package namespace or model results.
- The optional bootstrap cloud shows refitted models applied to the original input. Gray curves describe refit variability; the green curve is the empirical apparent ROC. The cloud is not a corrected ROC band or an external validation set.

## Restricted study data

The individual-level clinical and RT-qPCR data are not publicly available because of participant privacy. Requests should be directed to the corresponding author through the manuscript contact details. Access requires prior approval from the ethics committee of the authors' institution. No approval identifier, review timetable or guarantee of release is asserted here.

This code package covers the Fig. 4 model workflow only. It is not the availability statement for unrelated sequencing or mechanistic datasets, and it does not claim to reproduce the earlier 70:30 split analysis.

## 中文说明

本包供审稿人检查 Fig. 4 的建模代码和运行流程。模拟数据独立随机生成，不包含患者记录，不是对真实数据打乱、加噪或重新编码，也没有使用真实模型系数反推样本。快速模式用于程序检查；完整模式采用主 bootstrap 1000次、两阶段区间外层2000次×内层100次。所有演示结果均明确标注为模拟结果，不能用于核实论文具体数值。真实患者数据的获取须先获得作者所在单位伦理委员会审批。
