# ==========================================================
# PAPER 02 | NORMAL DISTRIBUTION PILOT | VERSION 2.0
# Empirical Assessment of Distributional Properties
# Author: Ebuka Emmanuel Ajaegbu
# StatInferra Research Programme
# Standalone base R script; no external packages required.
# ==========================================================

# STAGE 1: Population and experimental design ----------------
mu <- 500
sigma <- 20
B_values <- c(100L, 500L, 1000L, 5000L, 10000L)
M <- 1000L
seed <- 123L
quantile_probs <- c(0.025, 0.975)
quantile_type <- 7L
stopifnot(is.finite(mu), is.finite(sigma), sigma > 0,
          all(B_values >= 2), all(B_values == floor(B_values)),
          !anyDuplicated(B_values), M >= 2, M == floor(M))

# Keep the original pilot's default R random-number algorithm.
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(seed)
initial_rng_state <- .Random.seed

estimators <- c("Mean", "Variance", "SD", "Median", "Q025", "Q975")
true_values <- setNames(c(mu, sigma^2, sigma, mu,
                         qnorm(quantile_probs, mu, sigma)), estimators)
# Error scales have the same units as each corresponding estimand.
# This avoids division by zero or by a location-dependent true mean.
error_scales <- setNames(c(sigma, sigma^2, sigma, sigma, sigma, sigma),
                         estimators)

# STAGE 2: Repeated Monte Carlo simulation --------------------
# B = observations within ONE experiment.
# M = independent experiments within each B configuration.
# All six estimates in one row come from the SAME sample.
# No random numbers are consumed by the additional estimators.
experiment_list <- vector("list", length(B_values))
for (i in seq_along(B_values)) {
  B <- B_values[i]
  estimates <- matrix(NA_real_, nrow = M, ncol = length(estimators),
                      dimnames = list(NULL, estimators))
  for (j in seq_len(M)) {
    X <- rnorm(n = B, mean = mu, sd = sigma)
    q <- quantile(X, probs = quantile_probs, type = quantile_type,
                  names = FALSE)
    estimates[j, ] <- c(mean(X), var(X), sd(X), median(X), q)
  }
  experiment_list[[i]] <- data.frame(B = B, Experiment = seq_len(M),
                                     estimates, check.names = FALSE)
  message("Completed B = ", B, " | M = ", M)
}
simulation_data <- do.call(rbind, experiment_list)
rownames(simulation_data) <- NULL
final_rng_state <- .Random.seed

# STAGE 3: Theoretical reference values -----------------------
# For Normal data, exact mean and variance of mean, S^2 and S
# follow from Normal and chi-square sampling theory.
# Median/quantiles: first-order asymptotic SE only, not exact
# finite-B SE; leave unknown exact quantities as NA.
normal_reference <- function(B, estimator) {
  df <- B - 1
  c4 <- sqrt(2 / df) * exp(lgamma(B / 2) - lgamma(df / 2))
  truth <- unname(true_values[estimator])
  expected <- NA_real_
  variance <- NA_real_
  asymptotic_se <- NA_real_
  if (estimator == "Mean") {
    expected <- mu
    variance <- sigma^2 / B
  } else if (estimator == "Variance") {
    expected <- sigma^2
    variance <- 2 * sigma^4 / df
  } else if (estimator == "SD") {
    expected <- sigma * c4
    variance <- sigma^2 * (1 - c4^2)
  } else {
    p <- switch(estimator, Median = 0.5, Q025 = 0.025, Q975 = 0.975)
    density_at_q <- dnorm(truth, mu, sigma)
    asymptotic_se <- sqrt(p * (1 - p) / B) / density_at_q
    # Median is unbiased under symmetry (including even sample sizes).
    if (estimator == "Median") expected <- mu
  }
  bias <- expected - truth
  list(expected = expected, bias = bias, variance = variance,
       se = sqrt(variance), mse = variance + bias^2,
       asymptotic_se = asymptotic_se)
}

# STAGE 4: Performance measures and Monte Carlo uncertainty ---
# Empirical SE measures variability of ONE estimate across M runs.
# MCSE measures uncertainty of a reported performance statistic
# due to the finite number M of independent experiments.
# MCSE of variance/SE uses a plug-in large-M approximation;
# MCSE of RMSE uses the delta method. For this Normal pilot all
# relevant moments are finite. Do NOT blindly reuse for Cauchy/t3.
evaluate_estimator <- function(estimates, B, estimator) {
  m <- length(estimates)
  truth <- unname(true_values[estimator])
  scale <- unname(error_scales[estimator])
  ref <- normal_reference(B, estimator)
  errors <- estimates - truth
  bias <- mean(errors)
  empirical_variance <- var(estimates)
  empirical_se <- sqrt(empirical_variance)
  mse <- mean(errors^2)
  rmse <- sqrt(mse)
  mae <- mean(abs(errors))
  mcse_bias <- empirical_se / sqrt(m)
  mcse_mse <- sd(errors^2) / sqrt(m)
  mcse_mae <- sd(abs(errors)) / sqrt(m)
  mcse_variance <- sd((estimates - mean(estimates))^2) / sqrt(m)
  mcse_se <- if (empirical_se > 0) mcse_variance / (2 * empirical_se) else NA_real_
  mcse_rmse <- if (rmse > 0) mcse_mse / (2 * rmse) else NA_real_
  z <- qnorm(0.975)
  data.frame(
    B = B, M = m, Estimator = estimator,
    True_Value = truth, Average_Estimate = mean(estimates),
    Bias = bias, Empirical_Variance = empirical_variance,
    Empirical_SE = empirical_se, MSE = mse, RMSE = rmse, MAE = mae,
    MCSE_Bias = mcse_bias, MCSE_Variance = mcse_variance,
    MCSE_Empirical_SE = mcse_se, MCSE_MSE = mcse_mse,
    MCSE_RMSE = mcse_rmse, MCSE_MAE = mcse_mae,
    Bias_MC_Lower95 = bias - z * mcse_bias,
    Bias_MC_Upper95 = bias + z * mcse_bias,
    Theoretical_Expected_Estimate = ref$expected,
    Theoretical_Bias = ref$bias, Theoretical_Variance = ref$variance,
    Theoretical_SE = ref$se, Theoretical_MSE = ref$mse,
    Asymptotic_SE = ref$asymptotic_se,
    Error_Scale = scale, Standardised_Bias = bias / scale,
    Standardised_RMSE = rmse / scale, Standardised_MAE = mae / scale,
    Bias_Discrepancy_in_MCSE = if (is.finite(ref$bias) && mcse_bias > 0)
      (bias - ref$bias) / mcse_bias else NA_real_,
    stringsAsFactors = FALSE
  )
}
performance_list <- list()
for (B in B_values) {
  rows <- simulation_data[simulation_data$B == B, ]
  for (estimator in estimators) {
    performance_list[[length(performance_list) + 1L]] <-
      evaluate_estimator(rows[[estimator]], B, estimator)
  }
}
performance <- do.call(rbind, performance_list)
rownames(performance) <- NULL

# STAGE 5: Automated integrity checks -------------------------
# These check outputs and mathematical identities, not RNG quality.
identity_mse <- (performance$M - 1) / performance$M *
  performance$Empirical_Variance + performance$Bias^2
checks <- data.frame(
  Check = c("Expected experiment rows", "Unique B/experiment keys",
            "M rows for each configuration", "Finite individual estimates",
            "SD squared equals sample variance", "Ordered quantiles and median",
            "Expected performance rows", "MSE decomposition with M correction",
            "RMSE squared equals MSE", "Nonnegative empirical variances"),
  Passed = c(nrow(simulation_data) == length(B_values) * M,
             !anyDuplicated(simulation_data[c("B", "Experiment")]),
             all(table(simulation_data$B) == M),
             all(is.finite(as.matrix(simulation_data[estimators]))),
             isTRUE(all.equal(simulation_data$SD^2, simulation_data$Variance,
                              tolerance = 1e-12)),
             all(simulation_data$Q025 <= simulation_data$Median &
                 simulation_data$Median <= simulation_data$Q975),
             nrow(performance) == length(B_values) * length(estimators),
             isTRUE(all.equal(performance$MSE, identity_mse, tolerance = 1e-10)),
             isTRUE(all.equal(performance$RMSE^2, performance$MSE, tolerance = 1e-12)),
             all(performance$Empirical_Variance >= 0))
)
if (!all(checks$Passed)) stop("One or more output integrity checks failed.")

# STAGE 6: Publication-quality visualisations ----------------
colours <- c("#286C91", "#B58A45", "#087F75", "#7549A6", "#B44E61")
labels <- c(Mean = "Mean", Variance = "Variance", SD = "Standard deviation",
            Median = "Median", Q025 = "2.5th percentile", Q975 = "97.5th percentile")
credit <- "Ebuka Emmanuel Ajaegbu | StatInferra Research Programme"

panel_layout <- function() {
  par(mfrow = c(2, 3), mar = c(4.2, 4.4, 2.6, 1),
      oma = c(2.6, 0.4, 3.8, 0.4), las = 1, bg = "#FFFFFF",
      col.axis = "#43546A", col.lab = "#142D4E", col.main = "#142D4E")
}
figure_heading <- function(title, subtitle) {
  mtext(title, side = 3, outer = TRUE, line = 2, font = 2,
        cex = 1.35, col = "#142D4E")
  mtext(subtitle, side = 3, outer = TRUE, line = 0.55,
        cex = 0.86, col = "#43546A")
  mtext(credit, side = 1, outer = TRUE, line = 0.7,
        cex = 0.78, col = "#43546A")
}

plot_mean_distributions <- function() {
  old <- par(no.readonly = TRUE); on.exit(par(old))
  panel_layout()
  for (i in seq_along(B_values)) {
    B <- B_values[i]
    x <- simulation_data$Mean[simulation_data$B == B]
    se <- sigma / sqrt(B)
    h <- hist(x, breaks = 30, plot = FALSE)
    xr <- range(h$breaks, mu + c(-4, 4) * se)
    plot(h, freq = FALSE, col = "#286C91", border = "white",
         main = paste("B =", format(B, big.mark = ",")),
         xlab = "Estimated mean", ylab = "Density", xlim = xr,
         ylim = c(0, 1.13 * max(h$density, dnorm(mu, mu, se))))
    curve(dnorm(x, mu, se), from = xr[1], to = xr[2], add = TRUE,
          col = "#B58A45", lwd = 2)
    abline(v = mu, col = "#087F75", lwd = 1.5, lty = 2)
    if (i == 1L) legend("topright", c("Empirical", "Exact Normal", "True mean"),
                         col = c("#286C91", "#B58A45", "#087F75"),
                         lty = c(1, 1, 2), lwd = 2, bty = "n", cex = 0.65)
  }
  # Sixth panel: exact densities on shared axes.
  x <- seq(mu - 4 * sigma / sqrt(min(B_values)),
           mu + 4 * sigma / sqrt(min(B_values)), length.out = 1500)
  plot(x, dnorm(x, mu, sigma / sqrt(min(B_values))), type = "n",
       ylim = c(0, 1.1 * dnorm(mu, mu, sigma / sqrt(max(B_values)))),
       main = "Exact densities: common scale", xlab = "Estimated mean", ylab = "Density")
  for (i in seq_along(B_values))
    lines(x, dnorm(x, mu, sigma / sqrt(B_values[i])), col = colours[i], lwd = 2)
  legend("topright", paste("B =", format(B_values, big.mark = ",", trim = TRUE)),
         col = colours[seq_along(B_values)], lty = 1, lwd = 2, bty = "n", cex = 0.65)
  figure_heading("Sampling distributions of the mean",
                 "Normal population | Histograms use individual axis ranges; overlay uses a common scale")
}

plot_precision <- function() {
  old <- par(no.readonly = TRUE); on.exit(par(old))
  panel_layout()
  for (estimator in estimators) {
    d <- performance[performance$Estimator == estimator, ]
    exact <- all(is.finite(d$Theoretical_SE))
    reference <- if (exact) d$Theoretical_SE else d$Asymptotic_SE
    plot(d$B, d$Empirical_SE, log = "xy", type = "b", pch = 19,
         col = "#286C91", lwd = 2, ylim = range(d$Empirical_SE, reference),
         main = labels[estimator], xlab = "Observations per experiment (B)",
         ylab = "Standard error")
    lines(d$B, reference, col = "#B58A45", lwd = 2, lty = 2)
    legend("topright", c("Empirical", if (exact) "Exact" else "Asymptotic"),
           col = c("#286C91", "#B58A45"), lty = c(1, 2), lwd = 2,
           bty = "n", cex = 0.72)
  }
  figure_heading("Precision of six distributional estimators",
                 "Log-log scales | Exact or asymptotic theoretical reference as indicated")
}

plot_bias <- function() {
  old <- par(no.readonly = TRUE); on.exit(par(old))
  panel_layout()
  for (estimator in estimators) {
    d <- performance[performance$Estimator == estimator, ]
    yr <- range(0, d$Bias_MC_Lower95, d$Bias_MC_Upper95,
                d$Theoretical_Bias, na.rm = TRUE)
    plot(d$B, d$Bias, log = "x", pch = 19, col = "#286C91", ylim = yr,
         main = labels[estimator], xlab = "Observations per experiment (B)",
         ylab = "Bias")
    abline(h = 0, col = "#8594A5", lty = 3)
    arrows(d$B, d$Bias_MC_Lower95, d$B, d$Bias_MC_Upper95,
           angle = 90, code = 3, length = 0.035, col = "#286C91")
    if (all(is.finite(d$Theoretical_Bias)))
      lines(d$B, d$Theoretical_Bias, col = "#B58A45", lwd = 2, lty = 2)
  }
  figure_heading("Bias and Monte Carlo uncertainty",
                 "Bars: approximate 95% Monte Carlo intervals for bias | Gold: exact bias where available")
}

plot_standardised_rmse <- function() {
  old <- par(no.readonly = TRUE); on.exit(par(old))
  par(mar = c(5, 5, 4, 2), oma = c(2, 0, 0, 0), las = 1, bg = "white")
  cc <- c("#286C91", "#B58A45", "#087F75", "#7549A6", "#B44E61", "#55636F")
  plot(performance$B, performance$Standardised_RMSE, type = "n", log = "xy",
       xlab = "Observations per experiment (B)", ylab = "RMSE / population error scale",
       main = "Standardised estimation error")
  grid(col = "#E4E9EF")
  for (i in seq_along(estimators)) {
    d <- performance[performance$Estimator == estimators[i], ]
    lines(d$B, d$Standardised_RMSE, type = "b", col = cc[i],
          pch = c(16, 17, 15, 18, 1, 2)[i], lwd = 2)
  }
  legend("topright", unname(labels[estimators]), col = cc,
         lty = 1, lwd = 2, pch = c(16, 17, 15, 18, 1, 2), bty = "n", cex = 0.8)
  mtext("Scale = population SD for location/SD; population variance for variance", side = 3,
        line = 0.3, cex = 0.75, col = "#43546A")
  mtext(credit, side = 1, outer = TRUE, line = 0.5, cex = 0.75, col = "#43546A")
}

# STAGE 7: Export without rounding ---------------------------
# Format numeric values to 17 significant digits for round-trip
# preservation of R double precision; use explicit NA markers.
write_precise_csv <- function(data, file) {
  numeric_columns <- vapply(data, is.numeric, logical(1))
  out <- data
  out[numeric_columns] <- lapply(data[numeric_columns], function(x) {
    ifelse(is.na(x), "NA", sprintf("%.17g", x))
  })
  write.table(out, file = file, sep = ",", row.names = FALSE,
              quote = which(!numeric_columns), na = "NA", qmethod = "double")
}
output_dir <- file.path(path.expand("~"), "StatInferra_Research", "Paper_02",
                        paste0("Normal_Pilot_v2_", format(Sys.time(), "%Y%m%d_%H%M%S")))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
stopifnot(dir.exists(output_dir))

write_precise_csv(simulation_data, file.path(output_dir, "Pilot_v2_Experiment_Data.csv"))
write_precise_csv(performance, file.path(output_dir, "Pilot_v2_Performance.csv"))
write.csv(checks, file.path(output_dir, "Pilot_v2_Integrity_Checks.csv"), row.names = FALSE)
write_precise_csv(data.frame(Estimator = estimators,
                             True_Value = unname(true_values),
                             Error_Scale = unname(error_scales)),
                  file.path(output_dir, "Pilot_v2_Population_Properties.csv"))

metadata <- data.frame(
  Setting = c("Model", "Mean", "SD", "B values", "M", "Seed", "RNG kind",
              "Quantile type", "Total observations", "Total experiment rows",
              "Performance rows"),
  Value = c("Normal", mu, sigma, paste(B_values, collapse = ";"), M, seed,
            paste(RNGkind(), collapse = ";"), quantile_type,
            M * sum(as.double(B_values)), nrow(simulation_data), nrow(performance)))
write.csv(metadata, file.path(output_dir, "Pilot_v2_Design.csv"), row.names = FALSE)
saveRDS(list(initial = initial_rng_state, final = final_rng_state),
        file.path(output_dir, "Pilot_v2_RNG_States.rds"))

# Keep exact R objects as well as open CSV files.
saveRDS(list(design = metadata, experiments = simulation_data,
             performance = performance, checks = checks),
        file.path(output_dir, "Pilot_v2_Results.rds"))

save_plot <- function(fun, stem, width = 12, height = 8) {
  png(file.path(output_dir, paste0(stem, ".png")),
      width = width, height = height, units = "in", res = 300)
  tryCatch(fun(), finally = dev.off())
  pdf(file.path(output_dir, paste0(stem, ".pdf")), width = width, height = height)
  tryCatch(fun(), finally = dev.off())
}
save_plot(plot_mean_distributions, "Figure_01_Mean_Distributions")
save_plot(plot_precision, "Figure_02_Estimator_Precision")
save_plot(plot_bias, "Figure_03_Bias_and_MCSE")
save_plot(plot_standardised_rmse, "Figure_04_Standardised_RMSE", 10, 7)

capture.output(sessionInfo(), file = file.path(output_dir, "Session_Info.txt"))
writeLines(c(
  "NORMAL DISTRIBUTION PILOT v2.0 | Paper 02",
  "All six estimates within each row use the same random sample.",
  "B = simulated observations per experiment; M = experiments per B.",
  "Empirical SE = SD of the M estimates; MCSE = uncertainty of a performance estimate.",
  "MCSE variance and SE are large-M plug-in estimates; RMSE uses delta method.",
  "Bias intervals concern Monte Carlo uncertainty in bias, not parameter coverage.",
  "Exact reference moments are available for mean, variance and SD.",
  "Median has exact zero bias by symmetry; its SE benchmark is asymptotic.",
  "Quantile SE benchmarks are asymptotic; exact unknown quantities are NA.",
  "Quantile estimator uses R type 7. NA is not zero.",
  "Standardised errors divide by a population scale in matching units.",
  "Individual raw draws are not saved; design, seed and RNG states permit regeneration.",
  "The pilot is for method development, not confirmation of a new statistical theorem."
), file.path(output_dir, "README_Pilot_v2.txt"))

# STAGE 8: Display final results ------------------------------
print(performance[c("B", "Estimator", "True_Value", "Average_Estimate", "Bias",
                    "Empirical_SE", "RMSE", "MCSE_Bias")], digits = 8, row.names = FALSE)
print(checks, row.names = FALSE)
if (interactive()) {
  # Saved figures exist regardless of the size of RStudio's plot pane.
  View(performance)
  plot_precision()
}
message("\nPilot v2 completed. Output folder:\n", normalizePath(output_dir, winslash = "/"))
