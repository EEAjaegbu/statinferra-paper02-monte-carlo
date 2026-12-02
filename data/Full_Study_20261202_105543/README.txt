StatInferra Paper 02 | Comparative Monte Carlo | Protocol 1.0
Mode: FULL STUDY
M: 1000 | B: 100, 500, 1000, 5000, 10000 | seed: 123
Normal first, same RNG kind and seed as pilot. Sequential non-overlapping PRNG blocks.
Each row is one sample, all six statistics paired. Discrete quantiles type 1; continuous type 7.
All sample-statistic rows retained; original random observations not stored. RNG states reproduce samples.
Finite-run metrics can be finite even when theoretical moments are infinite. See status fields.
Cauchy mean, variance and SD have no finite population target; error metrics unavailable.
t3 variance has infinite MSE; empirical squared errors are descriptive only.
MCSE suppressed when necessary moments do not exist; zeros in finite runs are not proof of certainty.
Q90 absolute-error Monte Carlo intervals use binomial order-statistic ranks; conservative with ties.
Exact, numerical and asymptotic theoretical references are explicitly labelled.
Convergence exponents are descriptive fits, not asymptotic proofs. No substitution for zero errors.
Figures use original values except stated scales and omissions. Full data in CSV/RDS.
MD5 manifest covers exported files excluding itself. Keep the original R script with these outputs.
