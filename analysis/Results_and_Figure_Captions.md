# Paper 02 | Final statistical analysis

Ebuka Emmanuel Ajaegbu — StatInferra research programme

## Evidence and scope

This analysis uses the original `Full_Study_20261202_105543.zip` produced in R 4.5.2: ten models, five values of B (100, 500, 1,000, 5,000, 10,000), M = 1,000 independent experiments per model and B, 50,000 experiment records and 300,000 sample statistics. The design implies 166 million generated random observations. No new random samples were generated. The original archive passed its ZIP integrity test and all 46 recorded MD5 checks. A further 2,625 numerical comparisons of core performance measures, using the experiment-level CSV, passed the stated tolerance (absolute and relative tolerance 1e-8). These overlap the earlier independent verification and should not be added to it as distinct checks. All data used for the new figures are preserved in the accompanying CSVs. Exact, numerical and asymptotic theory are distinguished; missing or undefined values are not imputed.

## Results (manuscript-ready working text)

### 1. Mean estimation

Across the 45 finite-variance configurations, empirical standardised RMSE was between 95.04% and 104.49% of its exact reference, 1/sqrt(B). Empirical SE ranged between 95.09% and 104.47% of its exact theoretical value. At B = 100, standardised RMSE ranged from 0.095044 (Normal) to 0.104493 (Binomial); at B = 10,000, the values ranged from 0.009726 (Uniform) to 0.010272 (Exponential). These results are consistent with the exact variance relationship for the unbiased sample mean under independent sampling from populations with finite variance. They do not imply identical sampling-distribution shapes or tail probabilities. The Cauchy mean is excluded because the target population mean is undefined.

### 2. Variance estimation and fourth moments

For finite-fourth-moment populations, the standardised RMSE of the unbiased sample variance is sqrt([kappa - (B-3)/(B-1)]/B), where kappa is Pearson kurtosis. At B = 100, the Uniform population (kappa = 1.8) had an empirical standardised RMSE of 0.093279, compared with 0.290191 for the Exponential population (kappa = 9), a ratio of 3.11. The theoretical benchmarks were 0.090565 and 0.283200, respectively. Across all 40 eligible configurations, empirical standardised RMSE ranged from 96.02% to 105.62% of exact theory. This supports the fourth-moment explanation of variance-estimation difficulty. The study does not independently isolate skewness from kurtosis; only one parameterisation per model family is examined. Student t (3 df) and Cauchy are excluded from finite-MSE comparisons of variance.

### 3. Continuous quantile bias

At B = 100, Normal Type 7 lower and upper extreme-quantile biases were +1.559723 and -1.639265, respectively. Numerical order-statistic expectations were +1.645872 and -1.645872. For the Exponential distribution, the corresponding empirical biases were +0.050263 and -0.779388, with numerical references of +0.049421 and -0.799176. The asymmetry reflects the distribution-specific quantile functional and selected estimator convention. These illustrative models show that sample quantiles can underestimate the width of a central population probability interval at finite B. This finding concerns population quantiles, not confidence intervals for the mean; it does not imply all quantile estimators have inward bias. The full continuous-model table includes the other four continuous distributions.

### 4. Discrete quantile recovery

The inverse empirical CDF (Type 1) is evaluated using exact order-statistic probabilities. At B = 10,000, the Binomial 97.5th-percentile estimator recovered the target of 6 in 712 of 1,000 experiments (71.2%), with a Wilson 95% interval of [68.32%, 73.92%]; the theoretical recovery probability is 72.64%. This comparatively slow recovery is explained by the closeness of 0.975 to F(5), rather than by a failure of the random-number generator. Bernoulli and Poisson recorded 100% empirical recovery for their upper quantile at B = 10,000, whereas Geometric recorded 92%. Observed perfect recovery does not demonstrate exact theoretical certainty. All three discrete quantiles and all four models are retained in the supplementary CSV.

### 5. Heavy tails: Cauchy and Student t

The standard Cauchy sample mean retains the original population distribution at every B, with theoretical IQR 2. Its empirical IQR changed from 2.162106 to 2.069984 between B = 100 and B = 10,000, whereas the sample median IQR contracted from 0.219193 to 0.021078 (90.38% reduction). The mean is not treated as an estimator of a defined population mean. Under Student t (3 df), the sample variance targets the finite population variance 3 and is consistent, but its theoretical MSE is infinite. The finite-run empirical MSE declined from 3.082977 at B = 100 to 0.419093 at B = 5,000, before increasing to 0.569269 at B = 10,000. These finite-run values are descriptive only. The 90th percentile of absolute variance-estimation error declined from 1.582791 (95% Monte Carlo interval 1.492462–1.681057) to 0.402072 (0.375914–0.436044), a reduction of approximately 74.60%. Robust diagnostics reveal contraction without requiring finite squared-error expectation.

### 6. Descriptive convergence rates

Log-log slopes of standardised 90th-percentile absolute error across the five B values were -0.503 and -0.503 for the Normal variance and SD estimators, respectively, compared with -0.297 and -0.314 for Student t (3 df). The corresponding sample-mean slopes were -0.479 and -0.492. These are empirical summaries, not estimates establishing a universal asymptotic rate. All 180 convergence rows are provided, including unfitted cases. Finite-MSE RMSE slopes exclude undefined targets and infinite theoretical MSE; zero observed errors are not replaced with arbitrary positive constants. Discrete quantile slopes are not assigned a universal root-B reference.

### 7. Monte Carlo uncertainty

Of 207 evaluable standardised bias discrepancies (defined as empirical minus reference bias divided by estimated bias MCSE), 197 were within ±1.96 and ten were outside. These are descriptive diagnostic counts across different estimators and configurations; the comparisons are dependent within samples, and the count is not an independent interval-coverage experiment. Another 33 performance rows have zero observed bias MCSE. Zero is a finite-run observation, not proof of zero theoretical uncertainty. Moment requirements limit the interpretation of conventional MCSE formulas for several heavy-tailed estimators. For Cauchy mean, variance and SD, target-based errors are not defined. For Student t variance, finite-run MSE is not a finite theoretical performance criterion.

## Figure captions

1. **Mean estimation follows a common precision law.** Ratio of empirical to exact standardised RMSE for the nine finite-variance distributions at each B. The dashed horizontal line marks exact agreement. M = 1,000 in each configuration.
2. **Kurtosis explains variance-estimation precision.** Observed root-B-scaled standardised RMSE versus population Pearson kurtosis at B = 100 and B = 10,000. Dashed curves are exact finite-sample references. The eight models have finite fourth moments.
3. **Finite-sample bias of continuous extreme quantiles.** Type 7 quantile bias divided by population SD for Normal and Exponential models; points show empirical bias, error bars show approximate 95% Monte Carlo intervals, and dashed lines show numerical theoretical biases. Panel vertical scales differ.
4. **Discrete upper quantile recovery is model dependent.** Proportion of exact Type 1 recovery of the 97.5th percentile, with Wilson 95% Monte Carlo intervals and exact theoretical probabilities. The target is indicated in each panel.
5. **Heavy tails require different performance diagnostics.** A: Cauchy sample-mean and median IQR, with exact mean IQR benchmark. B: 90th percentile of absolute error of Student t (3 df) variance estimates with order-statistic Monte Carlo intervals. C: finite-run empirical MSE of Student t variance estimates, whose theoretical MSE is infinite.
6. **Heavy-tailed moment estimators show slower error reduction.** Descriptive slopes of log standardised 90th-percentile absolute error against log B, comparing Normal and Student t (3 df). The root-B line is a visual reference; no theoretical root-B claim is made for irregular variance or SD estimators.
7. **Monte Carlo uncertainty in bias assessment.** Standardised discrepancies between empirical and theoretical bias for 207 evaluable rows, with deterministic vertical offsets for legibility. The shaded band marks ±1.96; ten points outside it are highlighted. This is not a formal coverage experiment.
S1. **Finite-MSE convergence exponents.** Descriptive log-log RMSE slopes for all models and estimators where eligible and positive in all five configurations. Dashes indicate unfitted slopes, not zero convergence or zero error.

## Limitations and editorial decisions

The primary displays focus on selected representative models for readability; all original performance rows and convergence records remain available. The additional analysis does not rerun R, deserialize RDS objects, or inspect original observations not retained in the archive. No additional seeds or larger M sensitivity runs were conducted. Quantile estimators differ by distribution class (Type 1 versus Type 7); comparisons therefore reflect both distribution and estimator definition. The experiment is computational, not observational, and results are restricted to the specified scenarios. The contribution is comparative integration and transparent reproducible demonstration of established statistical properties, not discovery of new theorems. These results and captions should be reviewed by the author before manuscript publication.
