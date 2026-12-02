# StatInferra Research Programme — Paper 02
## Prospective comparative simulation protocol, version 1.0

**Author:** Ebuka Emmanuel Ajaegbu, Independent Researcher, Lagos, Nigeria  
**Status:** Proposed full-study protocol following a completed Normal pilot. Review and freeze before the full run. Not a preregistration or a completed research report.  
**Companion program:** `Paper_02_Comparative_Monte_Carlo_v1.R`

## 1. Aims (ADEMP)
Compare finite-simulation accuracy, precision, bias and stability of six sample statistics across ten specified probability models; assess agreement with theoretical reference values and descriptive convergence rates; contrast regular, discrete and heavy-tailed settings. The aim is a controlled numerical investigation of known statistical properties, not a proof of theory or a claim of new estimators. Event probability estimation and confidence-interval coverage of probability estimators belong to Paper 03; sampling-distribution normality and estimator comparisons are reserved for Papers 04 and 05.

Primary outputs: scaled RMSE for finite-MSE targets; 90th percentile of scaled absolute error for all defined targets; exact-target hit proportions for discrete quantiles; raw central empirical ranges for the Cauchy mean, variance and SD. Bias, empirical SE, MAE, Monte Carlo uncertainty and theoretical agreement are supporting outputs. Avoid interpreting a finite empirical squared error as a finite population MSE.

## 2. Data-generating mechanisms
Each model is fully specified; each experiment uses B iid draws, M independent pseudorandom experiment blocks per configuration. No real-world datasets or model fitting.

| Model | Parameters | Mean | Variance | Fourth central moment |
|---|---|---:|---:|---:|
| Normal | mean 500, SD 20 | 500 | 400 | 480000 |
| Bernoulli | p=0.12 | 0.12 | 0.1056 | 0.07214592 |
| Binomial | m=20, p=0.12 | 2.4 | 2.112 | 14.1554688 |
| Poisson | lambda=5 | 5 | 5 | 80 |
| Geometric | p=0.2, failures before success | 4 | 20 | 3620 |
| Uniform | [0,10] | 5 | 100/12 | 125 |
| Exponential | rate=0.2 | 5 | 25 | 5625 |
| Gamma | shape=2, rate=0.4 | 5 | 12.5 | 937.5 |
| Student t | df=3 | 0 | 3 | Infinite |
| Cauchy | location=0, scale=1 | Undefined | Undefined | Undefined as central moment |

B = 100, 500, 1,000, 5,000, 10,000; M = 1,000 for each of 50 configurations. Total = 50,000 experiment records, 166 million generated observations, 300,000 finite-run statistics. Normal is executed first using the pilot's R Mersenne-Twister/Inversion/Rejection RNG and initial seed 123, with no random draws in the theory or graphics stages. Preserve initial and per-configuration RNG state. No changing the seed in response to results. All statistics within an experiment use the same observations. Different configurations consume non-overlapping sequential blocks from the pseudorandom stream. Original samples are not retained; they can be regenerated from the source and saved RNG state under matching R settings.

M = 1,000 retains comparability with the pilot. For a regular unbiased Normal mean, the MCSE of estimated bias is SE/sqrt(M), about 3.16% of individual-estimate SE; the relative MCSE of MSE is sqrt(2/M), about 4.47%. These are planning benchmarks, not guarantees for all distributions. Heavy-tailed metrics can be much less stable or lack conventional MCSEs. Any subsequent independent sensitivity runs must be documented separately with a prospective design and seed, not used to discard unfavourable outcomes.

## 3. Estimands and methods
Targets: population mean, variance, SD, median, Q(0.025), Q(0.975). Quantiles use Q(p) = inf{x:F(x)>=p}. Estimate with sample mean, sample variance with divisor B-1, sample SD, and sample quantiles. Continuous quantiles use R type 7 (linear interpolation, retaining the pilot convention); discrete quantiles use type 1 (inverse empirical CDF, observed integer outcomes). This is a deliberate method distinction, so comparisons of quantile errors reflect both model and quantile convention. Do not claim an isolated causal effect of shape. No undefined target is replaced by a location parameter.

## 4. Performance and theoretical benchmarks
For a defined target theta, errors e_j = estimate_j - theta. Estimate bias = mean(e_j), empirical SE = sd(estimates), MSE = mean(e_j^2), RMSE = sqrt(MSE), MAE = mean(abs(e_j)). The MSE identity uses the correction (M-1)/M times empirical variance plus squared empirical bias. The scale is population SD for location, SD and quantile targets, and population variance for the variance target; for Cauchy quantiles only, half-IQR is used. Scales are not identical concepts across all models, so interpret cross-model comparisons accordingly. Also report median and 90th percentile of absolute errors and a distribution-free, order-statistic Monte Carlo interval for the latter.

Exact mean benchmark: E(mean)=mu and Var(mean)=variance/B when finite. Exact sample-variance benchmark: E(S^2)=variance and Var(S^2)=[mu4-(B-3)/(B-1)*variance^2]/B when fourth moment finite. Normal SD uses exact chi-distribution moments. Other regular SD estimators use first-order delta-method SE sqrt((mu4-variance^2)/(4*variance*B)); exact bias is not claimed. Continuous quantile asymptotic SE = sqrt(p*(1-p)/B)/f(Q(p)), when density positive and regular. Finite-B continuous type-7 expectation is evaluated by numerical integration of the appropriate weighted order statistics (Beta CDF transform), with convergence status and quadrature error retained; symmetric median expectations are exact. Exact finite-B variances of continuous quantiles are not computed. Discrete type-1 order statistic k=ceil(B*p) has CDF P(X_(k)<=x)=P(Binomial(B,F(x))>=k); compute its bias, variance, MSE and exact-hit probability by summation, with documented tail truncation for unbounded support. No continuous quantile SE formula is applied to discrete distributions. The finite-support computation is exact up to floating-point error; infinite-support truncation is numerical, not exact.

Monte Carlo standard errors: bias sd(e)/sqrt(M), MSE sd(e^2)/sqrt(M), MAE sd(abs(e))/sqrt(M), variance using plug-in sd((estimate-mean(estimate))^2)/sqrt(M), empirical SE and RMSE by delta method. Approximate pointwise 95% bias intervals use 1.96 MCSE; these are uncertainty intervals for the estimated performance measure, not confidence intervals for the original population parameter. Suppress unavailable MCSEs based on required moments. Zero empirical variability is not proof of zero uncertainty. Discrete quantile hit proportions use Wilson intervals. No multiple-testing claims or formal coverage study are made. For Q90 of absolute errors, a binomial order-statistic interval is used; conservative for ties.

Heavy tails: t3 has finite mean and variance but infinite fourth moment. Sample mean MSE exists, but conventional MSE MCSE needs a fourth moment and is not supplied. Sample variance is unbiased with infinite variance and MSE; finite-run RMSE and MAE are descriptive summaries, and conventional bias/MAE/MSE MCSEs are unavailable. Sample SD has finite second moment but infinite fourth moment, so bias MCSE may exist but MSE/SE MCSEs do not. For Cauchy, sample mean has the same Cauchy distribution as a single draw; mean/variance/SD population targets are undefined and corresponding errors are NA. Report raw medians and central ranges for these statistics, not convergence to a nonexistent parameter. Quantile order statistics can have finite moments even with Cauchy data; for a tail index alpha and type-7 ranks k,j, absolute moment orders r < alpha*min(k,B+1-j) exist (for the specified distributions). At B=100, the extreme Cauchy sample quantiles have finite second but not fourth moments. Do not use ordinary MSE MCSE there.

Convergence: regress log(scaled error) on log(B) across five configurations only when all five errors are strictly positive and targets/metrics applicable. For finite-MSE regular continuous estimators and regular moment estimators the root-B reference exponent is -0.5; not for discrete quantiles or t3 variance/SD. No artificial offsets for zero errors and no interpretation of descriptive slopes as exact asymptotic rates. The robust Q90 error and median absolute error are useful when MSE is infinite. The Cauchy raw sample mean and median central widths are compared without treating location as a mean target.

## 5. Reproducibility, verification, and reporting
Execute the smoke test first to detect runtime problems, then the full run unchanged. Review all 21 integrity checks, compare Normal block with the archived v2 pilot, check theoretical quantities independently, recompute performance from experiment-level records, verify RDS and MD5 manifest, inspect all figures, and assess numerical quadrature/truncation diagnostics. The script saves CSV, RDS, configuration RNG states, session info, original source when its path is available, and PDF/300 DPI PNG figures. The tests verify output identities and selected theory/eligibility conditions, not random generator quality or exhaustive correctness. If any runtime or methodology correction is necessary, preserve failed output, document the change and version the protocol before rerunning. The final manuscript should acknowledge only one parameterisation per family, fixed M and seed, differences in scales/quantile conventions, finite number of B values, and absence of real-data evidence.

## 6. Focused methodological literature
- Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation studies to evaluate statistical methods. *Statistics in Medicine, 38*, 2074–2102. https://doi.org/10.1002/sim.8086 — ADEMP, Monte Carlo uncertainty, simulation design and reporting.
- Hyndman, R. J., & Fan, Y. (1996). Sample quantiles in statistical packages. *The American Statistician, 50*, 361–365. https://doi.org/10.1080/00031305.1996.10473566 — explicit quantile conventions.
- Ma, Y., Genton, M. G., & Parzen, E. (2011). Asymptotic properties of sample quantiles of discrete distributions. *Annals of the Institute of Statistical Mathematics, 63*, 227–243. https://pure.psu.edu/en/publications/asymptotic-properties-of-sample-quantiles-of-discrete-distributio/ — cautions regarding classical quantile asymptotics for discrete distributions; their mid-distribution method is not used here.
- R Core Team. Sample Quantiles (R stats documentation). https://search.r-project.org/R/refmans/stats/help/quantile.html — implementation of type 1 and type 7.
- University of Minnesota, Stat 3701, Statistical Models Part II. https://www.stat.umn.edu/geyer/3701/notes/models2.html — Cauchy mean versus median and regular quantile asymptotics.
- Siegrist, K. The Student t Distribution. https://stats.libretexts.org/Bookshelves/Probability_Theory/Probability_Mathematical_Statistics_and_Stochastic_Processes_(Siegrist)/05%3A_Special_Distributions/5.10%3A_The_Student_t_Distribution — existence of t moments.

This is a focused methodological foundation, not a comprehensive systematic review. Full literature synthesis and manuscript development follow the verified full-study results.
