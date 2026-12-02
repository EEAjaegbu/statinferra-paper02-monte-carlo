# Data and supplementary materials guide

The authoritative empirical evidence is `data/Full_Study_20261202_105543.zip`; the extracted folder contains identical payloads. The data are synthetic, not records of human participants. Each CSV has a header row. R's `NA` indicates not applicable, undefined or unavailable; `Inf` is a distinct mathematical value. A finite-run summary is not necessarily a finite theoretical performance measure.

| Original file | Grain and interpretation |
|---|---|
| 01_Population_Properties.csv | 60 model–estimator records: theoretical target, scale, moment limits, quantile convention |
| 02_Experimental_Design.csv | 50 model–B configurations; M, number of observations and initial seed |
| 03_Theoretical_References.csv | 300 model–B–estimator benchmarks: exact, numerical or asymptotic, as documented in Reference_Method |
| 04_Experiment_Data.csv | 50,000 records, keyed by Model, B, Experiment; six sample statistics computed on the same sample |
| 05_Estimator_Performance.csv | 300 model–B–estimator records; empirical summaries, eligibility and theoretical references |
| 06_Convergence_Rates.csv | 180 model–estimator–metric records; descriptive log-log fits over five positive error values where eligible |
| 07_Heavy_Tail_Diagnostics.csv | Student_t3 and Cauchy results; finite-run and robust summaries |
| 08_Discrete_Quantile_Diagnostics.csv | Exact-target recovery for discrete median and extreme quantiles, observed proportions and Wilson intervals |
| 09_Integrity_Checks.csv | 21 checks from original R execution |
| 10_MD5_Manifest.csv | 46 checksums for original output files; excludes itself |

## Important variables

- `B`: observations per experiment; `M`: independent experiment repetitions (1,000); `Experiment`: within-configuration identifier.
- `Mean`, `Variance`, `SD`, `Median`, `Q025`, `Q975`: sample mean, variance with B−1 divisor, SD, 50th, 2.5th and 97.5th percentile. Quantile Type 1 for discrete models, Type 7 for continuous models.
- `True_Value`, `Target_Defined`, `Error_Scale`: estimand and scaling eligibility. For finite-variance models, scale is population SD except for variance (population variance). For Cauchy median and quantiles, scale is half-IQR = 1, not population SD. Standardised error magnitudes across these conventions are not strictly like-for-like; fixed scale does not alter log-log slopes.
- `Estimator_Moment_Order_Limit`: strict upper bound on finite absolute moment orders; `MSE_Status` and `Bias_MCSE_Status` flag eligibility. Cauchy mean/variance/SD targets are undefined; t3 variance has infinite MSE; t3 SD has finite MSE but its ordinary MSE MCSE is unavailable.
- `Average_Estimate_Finite_Run`, `Empirical_Variance_Finite_Run`, `Empirical_SE_Finite_Run`: descriptive summaries across M experiments, including cases with undefined theoretical moments.
- `Bias`, `MSE_Finite_Run`, `RMSE_Finite_Run`, `MAE_Finite_Run`: signed average error (when eligible), average squared error, its square root, and mean absolute error. Finite-run MSE can remain finite under an infinite theoretical MSE.
- `MCSE_*`, `Bias_MC_Lower95`, `Bias_MC_Upper95`: plug-in Monte Carlo uncertainty measures where required moments exist. A zero MCSE does not establish zero theoretical uncertainty.
- `Estimate_Q05` to `Estimate_Q95`, `Estimate_IQR`, `Estimate_Central90_Width`: descriptive distribution of individual estimates. `Absolute_Error_Q90` and associated MC limits: robust absolute error and order-statistic interval.
- `Discrete_Exact_Hits`, `Discrete_Hit_Proportion`, `Hit_Wilson_*`: exact target recovery counts, proportions and Wilson intervals; `Theory_Hit_Probability` is the theoretical comparison.
- `Bias_Discrepancy_in_MCSE`: (empirical bias − theoretical bias)/estimated bias MCSE, available only when the reference is finite and MCSE positive. Within-block results are dependent; 207 eligible rows, 10 outside ±1.96 across seven blocks.
- `Theory_*`, `Asymptotic_SE`, `Reference_Method`, `Discrete_Omitted_Tail`, `Numerical_Integration_Abs_Error`: distinguish mathematical benchmarks and approximation conditions. Numerical expectations and infinite-support truncation are not exact symbolic results.
- `Exponent`: log-error versus log-B fitted slope, not a proven asymptotic rate. Unfitted cells are NA, not zero. Root-B reference is not imposed for irregular t3 variance/SD or discrete quantiles.

## Supplementary analysis

The `analysis/tables/` files are subsets or derived versions of the original performance, discrete-quantile and convergence tables. Table 03, Table 05 and the complete performance supplement contain Cauchy records; apply the scaling note above. The manuscript's Figure S1 caption explains the t3 SD eligibility and Cauchy scaling. The new `validation/Bias_MCSE_Block_Summary.csv` and `Bias_MCSE_Outside_1_96.csv` supply the detailed evidence behind the revised manuscript's block-level discussion.
