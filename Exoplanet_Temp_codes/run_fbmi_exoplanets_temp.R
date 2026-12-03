# ==============================================================================
# FBMI (Fuzzy Bayesian Multiple Imputation) — optimized exoplanet runner
# Source: https://github.com/GZanos/Fuzzy_Multiple_Imputation
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)
#work_dir <- if (length(args) >= 1) args[[1]] else getwd()
work_dir <- "/Users/georgecharizanos/Desktop/Current Papers/Exoplanets/CodesGivingBaselineV2/Exoplanet_Temp_codes"
setwd(work_dir)

feature_list_file <- if (length(args) >= 2 && nzchar(args[[2]])) args[[2]] else NA_character_
run_tag <- if (length(args) >= 3 && nzchar(args[[3]])) args[[3]] else "default"
# Optional run tag from the repeatability launcher; leaves CLI behaviour intact.
env_run_tag <- Sys.getenv("FBMI_RUN_TAG", unset = "")
if (nzchar(env_run_tag)) run_tag <- env_run_tag

util_candidates <- c(
  file.path(work_dir, "DBDA2E-utilities.R"),
  file.path(dirname(work_dir), "10pc", "DBDA2E-utilities.R"),
  file.path(dirname(work_dir), "30pc", "DBDA2E-utilities.R")
)
util_path <- util_candidates[file.exists(util_candidates)][1]
if (!is.na(util_path)) suppressWarnings(try(source(util_path), silent = TRUE))

req <- c("dplyr", "rjags", "runjags", "coda")
to_install <- setdiff(req, rownames(installed.packages()))
if (length(to_install)) {
  options(repos = c(CRAN = "https://cloud.r-project.org"))
  install.packages(to_install, dependencies = TRUE)
}
library(dplyr)
library(rjags)
library(runjags)
library(coda)
if (!interactive()) pdf(NULL)

# ---- User-specified FBLIR Hyperparameter Configuration ----
JAGS_N_CHAINS <- 4
JAGS_ADAPT <- 1500
JAGS_BURNIN <- 2000
JAGS_THIN <- 15
JAGS_SAMPLE <- 10000

# GC Instability test: retain the original MCMC lengths and fuzzy grid.
# Use the non-parallel rjags implementation to isolate RNG issues first.
# Set FBMI_JAGS_METHOD=parallel later to test the original parallel backend.
JAGS_METHOD <- Sys.getenv("FBMI_JAGS_METHOD", unset = "rjags")
if (!JAGS_METHOD %in% c("rjags", "parallel")) {
  stop("FBMI_JAGS_METHOD must be 'rjags' or 'parallel'")
}
# This controls R's RNG. JAGS also needs its own explicit per-chain RNG.
RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")


# GC: taking a much larger range for parameter search improves the FBMI result by ~5.67%! So I changed the ranges.
M_VALUES <- seq(-6, 6, by = 0.2) # GC: Modified
SYMMETRY_THRESHOLDS <- c(0.1, 0.25, 0.75, 0.5, 1, 1.5, 2.5, 3, 5) # GC: Modified
K_VALUES <- seq(-6, 6, by = 0.2) # GC: Modified
UNCERTAINTY_WEIGHTS <- c(0, 0.25, 0.5, 0.75, 1, 1.5, 2) # GC: Modified
FUZZIFY_SCALES <- c(0.005, 0.025, 0.01, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8) # HD: Modified # GC: Modified

TUNE_HOLDOUT_FRAC <- 0.2 #tune fuzzy part on wholistic dataset

id_col <- "pl_name"
target_col <- "pl_eqt"
set.seed(123)

train <- read.csv("train_fbmi.csv", stringsAsFactors = FALSE)
train[[target_col]] <- suppressWarnings(as.numeric(train[[target_col]]))
all_feature_cols <- setdiff(colnames(train), c(id_col, target_col))
for (fc in all_feature_cols) train[[fc]] <- suppressWarnings(as.numeric(train[[fc]]))

if (!is.na(feature_list_file) && file.exists(feature_list_file)) {
  feature_cols <- intersect(readLines(feature_list_file), all_feature_cols)
  feature_cols <- feature_cols[nzchar(feature_cols)]
} else {
  feature_cols <- all_feature_cols
}
if (length(feature_cols) < 2) stop("Feature list too small")

obs_idx <- which(!is.na(train[[target_col]]))
miss_idx <- which(is.na(train[[target_col]]))
cat("FBMI tag=", run_tag, "| P=", length(feature_cols),
    "| obs=", length(obs_idx), "| miss=", length(miss_idx), "\n")
cat("Features:", paste(feature_cols, collapse = ", "), "\n")

GFN.multi_vec <- function(beta_gfn, X_mean, X_var, symmetry.threshold = 4) {
  b_m <- beta_gfn[1]; b_v <- beta_gfn[2]
  mean <- b_m * X_mean
  variance <- (X_var * b_m^2) + (b_v * X_mean^2) + (X_var * b_v)
  for (iter in 1:20) {
    ok <- is.finite(variance) & (variance > 0) & (mean != 0) &
      (abs(mean / sqrt(pmax(variance, 1e-300))) < symmetry.threshold)
    if (!any(ok)) break
    variance[ok] <- variance[ok] * 0.1
  }
  cbind(Mean = mean, Variance = variance)
}

defuzzify_vec <- function(means, vars, k, m, symmetry.threshold) {
  out <- means
  valid <- is.finite(means) & is.finite(vars) & (vars > 0)
  if (!any(valid)) return(out)
  delta <- abs(means[valid] / sqrt(vars[valid]))
  adj <- m / (1 + exp(-k * (delta - symmetry.threshold)))
  use_adj <- delta <= symmetry.threshold
  tmp <- means[valid]
  tmp[use_adj] <- means[valid][use_adj] + adj[use_adj] * vars[valid][use_adj]
  out[valid] <- tmp
  out
}

gfn_predict_unimodal <- function(Xz, beta0_gfn, beta_gfn_w, sigma_gfn, fuzz_var, sym_thr) {
  n <- nrow(Xz); p <- ncol(Xz)
  Y_mean <- rep(beta0_gfn[1], n)
  Y_var <- rep(beta0_gfn[2], n)
  for (j in seq_len(p)) {
    prod <- GFN.multi_vec(beta_gfn_w[j, ], Xz[, j], rep(fuzz_var, n), symmetry.threshold = sym_thr)
    Y_mean <- Y_mean + prod[, 1]
    Y_var <- Y_var + prod[, 2]
  }
  cbind(Mean = Y_mean + sigma_gfn[1], Variance = Y_var + sigma_gfn[2])
}
X_full_df <- train[, feature_cols, drop = FALSE]
Y_full <- train[, target_col]

X_obs <- as.matrix(X_full_df[obs_idx, , drop = FALSE])
x_means <- colMeans(X_obs, na.rm = TRUE)
x_sds <- apply(X_obs, 2, sd, na.rm = TRUE)
x_sds[!is.finite(x_sds) | x_sds == 0] <- 1e-6
X_obs_z <- scale(X_obs, center = x_means, scale = x_sds)
Y_obs_raw <- Y_full[obs_idx]

median_training_target <- median(Y_obs_raw[is.finite(Y_obs_raw)])
cat("Training pl_eqt median (expected log10 Kelvin, around 3):",
    median_training_target, "\n")
if (!is.finite(median_training_target) ||
    median_training_target < 1 || median_training_target > 5) {
  stop(
    "Expected log10-transformed pl_eqt in train_fbmi.csv, but median is ",
    median_training_target, ". Check preprocessing before benchmarking."
  )
}

y_mean <- mean(Y_obs_raw)
y_sd <- sd(Y_obs_raw)
if (!is.finite(y_sd) || y_sd == 0) y_sd <- 1e-6
Y_obs_z <- (Y_obs_raw - y_mean) / y_sd
P <- ncol(X_obs_z)

modelString <- "
model {
  for (i in 1:N_obs) {
    y[i] ~ dnorm(mu[i], tau)
    mu[i] <- beta0 + inprod(beta[1:P], X[i,1:P])
  }
  beta0 ~ dnorm(0, tau_beta0)
  tau_beta0 ~ dgamma(1, 1)
  for (j in 1:P) {
    beta[j] ~ dnorm(0, tau_beta[j])
    tau_beta[j] ~ dgamma(alpha_beta, beta_beta)
  }
  alpha_beta ~ dgamma(1, 1)
  beta_beta ~ dgamma(1, 1)
  tau ~ dgamma(1, 1)
  sigma <- 1 / sqrt(tau)
  sigma2_resid <- 1/tau
}
"

model_file <- paste0("exoplanet_FBMI_model_", run_tag, ".txt")
writeLines(modelString, con = model_file)

jags_monitor <- c("beta0", "beta", "sigma", "tau_beta0", "tau_beta", "sigma2_resid")

cat("JAGS (", run_tag, "): N=", nrow(X_obs_z), " P=", P,
    " chains=", JAGS_N_CHAINS, " adapt=", JAGS_ADAPT,
    " burnin=", JAGS_BURNIN, " thin=", JAGS_THIN, " sample=", JAGS_SAMPLE, "\n")
t0 <- proc.time()
# Four independent, explicitly seeded JAGS chains.  A single set.seed() in R
# does NOT specify the JAGS RNG state in the original parallel code.
jags_inits <- lapply(seq_len(JAGS_N_CHAINS), function(chain_id) {
  list(
    .RNG.name = "base::Mersenne-Twister",
    .RNG.seed = as.integer(20261127L + chain_id * 1000L)
  )
})
cat("JAGS backend:", JAGS_METHOD, "| chain seeds:",
    paste(vapply(jags_inits, function(z) z$.RNG.seed, integer(1)), collapse = ", "), "\n")
runJagsOut <- run.jags(
  method = JAGS_METHOD,
  inits = jags_inits,
  model = model_file,
  data = list(X = as.matrix(X_obs_z), y = as.numeric(Y_obs_z), N_obs = nrow(X_obs_z), P = P),
  n.chains = JAGS_N_CHAINS,
  adapt = JAGS_ADAPT,
  burnin = JAGS_BURNIN,
  thin = JAGS_THIN,
  sample = JAGS_SAMPLE,
  monitor = jags_monitor
)
mcmc_mat <- as.matrix(as.mcmc.list(runJagsOut))
cat("JAGS done in", round((proc.time() - t0)[3] / 60, 2), "min | samples=", nrow(mcmc_mat), "\n")
# Keep raw posterior samples for exact equality comparisons and investigation.
saveRDS(mcmc_mat, file = paste0("FBMI_posterior_", run_tag, ".rds"))



if (Sys.getenv("FBMI_SKIP_DIAGNOSTICS", unset = "0") != "1") {
########### GC: CHECK DIAGNOSTICS #######################

mcmcCoda <- as.mcmc.list(runJagsOut)

parameterNames <- coda::varnames(mcmcCoda)

# Exclude posterior predictive observations
parameterNames <- parameterNames[
  !grepl("^yrep\\[", parameterNames)
]

# PDF output location
pdf_file <- file.path(
  work_dir,
  paste0("MCMC_Diagnostics_", run_tag, ".pdf")
)

# Save all diagnostics in one PDF
save_mcmc_pdf <- function(codaObject, parameters, filename) {
  
  # Override the automatic graphics-window opening
  # only inside this function
  openGraph <- function(...) invisible(NULL)
  
  diagMCMC_pdf <- diagMCMC
  environment(diagMCMC_pdf) <- environment()
  
  # Landscape A4 PDF
  pdf(
    file = filename,
    width = 11.7,
    height = 8.3,
    onefile = TRUE,
    paper = "special",
    title = "FBMI - JAGS MCMC Diagnostics"
  )
  
  on.exit(dev.off(), add = TRUE)
  
  for (parName in parameters) {
    diagMCMC_pdf(
      codaObject = codaObject,
      parName = parName
    )
  }
}

# Generate PDF
save_mcmc_pdf(
  codaObject = mcmcCoda,
  parameters = parameterNames,
  filename = pdf_file
)

cat("\nMCMC diagnostics saved to:\n", pdf_file, "\n")
cat("Total parameters:", length(parameterNames), "\n")

# OPTIONAL: Also display the original diagnostic windows
SHOW_WINDOWS <- FALSE

if (SHOW_WINDOWS) {
  for (parName in parameterNames) {
    diagMCMC(
      codaObject = mcmcCoda,
      parName = parName
    )
  }
}

mcmc_mat <- as.matrix(mcmcCoda)

########################################################
} else {
  cat("Skipping diagnostic PDF during repeatability test (MCMC samples saved to RDS).\n")
}



beta0_gfn <- c(mean(mcmc_mat[, "beta0"]), var(mcmc_mat[, "beta0"]))
beta_gfn_matrix <- matrix(NA_real_, nrow = P, ncol = 2,
                          dimnames = list(colnames(X_obs_z), c("Mean", "Variance")))
for (j in seq_len(P)) {
  beta_samples <- mcmc_mat[, paste0("beta[", j, "]")]
  tau_beta_samples <- mcmc_mat[, paste0("tau_beta[", j, "]")]
  beta_gfn_matrix[j, ] <- c(mean(beta_samples), var(beta_samples) + 0.5 * mean(1 / tau_beta_samples))
}
sigma_gfn <- c(0, mean(mcmc_mat[, "sigma2_resid"]))

X_full_z <- sweep(as.matrix(X_full_df), 2, x_means, FUN = "-")
X_full_z <- sweep(X_full_z, 2, x_sds, FUN = "/")
X_full_z[is.na(X_full_z)] <- 0

n_tune <- max(30, floor(TUNE_HOLDOUT_FRAC * length(obs_idx)))
# Freeze fuzzy tuning observations independently of anything JAGS or runjags
# might have done to R's RNG state.
set.seed(98942)
tune_pos <- sample.int(length(obs_idx), n_tune)
tune_rows <- obs_idx[tune_pos]
X_tune_z <- X_full_z[tune_rows, , drop = FALSE]
Y_tune_raw <- Y_full[tune_rows]

cache_keys <- expand.grid(
  uncertainty_weight = UNCERTAINTY_WEIGHTS,
  fuzzify_variance = FUZZIFY_SCALES,
  symmetry.threshold = SYMMETRY_THRESHOLDS
)
cache <- new.env(parent = emptyenv())
cat("Caching", nrow(cache_keys), "GFN configs...\n")
for (i in seq_len(nrow(cache_keys))) {
  uw <- cache_keys$uncertainty_weight[i]
  fv <- cache_keys$fuzzify_variance[i]
  st <- cache_keys$symmetry.threshold[i]
  beta_w <- beta_gfn_matrix
  beta_w[, 2] <- beta_gfn_matrix[, 2] * uw + (1 - uw) * mean(beta_gfn_matrix[, 2])
  key <- paste(c(uw, fv, st), collapse = "|")
  cache[[key]] <- gfn_predict_unimodal(X_tune_z, beta0_gfn, beta_w, sigma_gfn, fv, st)
}

fblr_grid <- expand.grid(
  m = M_VALUES,
  symmetry.threshold = SYMMETRY_THRESHOLDS,
  k = K_VALUES,
  uncertainty_weight = UNCERTAINTY_WEIGHTS,
  fuzzify_variance = FUZZIFY_SCALES
)
cat("Scanning", nrow(fblr_grid), "defuzzify combinations...\n")
best_mae <- Inf
best_params <- NULL
for (i in seq_len(nrow(fblr_grid))) {
  params <- fblr_grid[i, ]
  key <- paste(c(params$uncertainty_weight, params$fuzzify_variance, params$symmetry.threshold), collapse = "|")
  Y_est <- cache[[key]]
  pred_z <- defuzzify_vec(Y_est[, 1], Y_est[, 2], params$k, params$m, params$symmetry.threshold)
  pred <- pred_z * y_sd + y_mean
  mae <- mean(abs(pred - Y_tune_raw), na.rm = TRUE)
  if (is.finite(mae) && mae < best_mae) {
    best_mae <- mae
    best_params <- params
  }
}
cat("Best holdout MAE (log10 Kelvin):", best_mae, "\n")
print(best_params)
lock_file <- Sys.getenv("FBMI_LOCK_PARAMS", unset = "")
if (nzchar(lock_file) && file.exists(lock_file)) {
  locked <- read.csv(lock_file, stringsAsFactors = FALSE)
  for (nm in c("m", "symmetry.threshold", "k", "uncertainty_weight", "fuzzify_variance")) {
    best_params[[nm]] <- locked[[nm]][1]
  }
  cat("Locked GFN params from", lock_file, "\n")
  print(best_params)
}

beta_w_best <- beta_gfn_matrix
beta_w_best[, 2] <- beta_gfn_matrix[, 2] * best_params$uncertainty_weight +
  (1 - best_params$uncertainty_weight) * mean(beta_gfn_matrix[, 2])
Y_miss <- gfn_predict_unimodal(
  X_full_z[miss_idx, , drop = FALSE],
  beta0_gfn, beta_w_best, sigma_gfn,
  best_params$fuzzify_variance, best_params$symmetry.threshold
)
pred_z <- defuzzify_vec(Y_miss[, 1], Y_miss[, 2], best_params$k, best_params$m, best_params$symmetry.threshold)
pred_log <- as.numeric(pred_z) * y_sd + y_mean
log_lo <- min(Y_obs_raw, na.rm = TRUE) - 1
log_hi <- max(Y_obs_raw, na.rm = TRUE) + 1
ok_log <- is.finite(pred_log) & pred_log >= log_lo & pred_log <= log_hi
if (any(!ok_log) && "teq_phys" %in% names(train)) {
  # teq_phys may be stored in Kelvin or already in log10(Kelvin), as in train_fbmi.csv.
  fallback <- suppressWarnings(as.numeric(train[["teq_phys"]][miss_idx]))
  fallback_is_log <- median(fallback, na.rm = TRUE) < 10
  fallback_log <- if (fallback_is_log) fallback else log10(pmax(fallback, 1e-300))
  use_fb <- !ok_log & is.finite(fallback_log) & (fallback_is_log | fallback > 0)
  pred_log[use_fb] <- fallback_log[use_fb]
  cat("Replaced", sum(use_fb),
      "out-of-range GFN log10 predictions with log10(teq_phys)\n")
}

out <- data.frame(
  pl_name = train[[id_col]][miss_idx],
  predicted_eqt_log10 = pred_log,       # FBMI model output: log10(Kelvin)
  predicted_eqt = 10^pred_log,         # benchmark output: Kelvin
  stringsAsFactors = FALSE
)
cat("FBMI predictions in Kelvin (summary):\n")
print(summary(out$predicted_eqt))
if (any(!is.finite(out$predicted_eqt))) {
  stop("FBMI Kelvin predictions contain Inf or NA; inspect pred_log.")
}
write.csv(out, paste0("fbmi_predictions_log_", run_tag, ".csv"), row.names = FALSE)
write.csv(
  cbind(best_params, holdout_MAE_log10 = best_mae, n_features = length(feature_cols),
        features = paste(feature_cols, collapse = ";"),
        selected_distribution = "unimodal"),
  paste0("fbmi_best_params_", run_tag, ".csv"),
  row.names = FALSE
)
cat("Wrote predictions for", run_tag, "(", nrow(out), "rows)\n")
cat("=== FBMI COMPLETE:", run_tag, "===\n")


# ============================================================
# FBMI BENCHMARK: PREDICTIONS + ERROR METRICS IN ONE EXCEL
# ============================================================

library(readxl)
library(openxlsx)

# 1. Prepare FBMI predictions and remove duplicate planet names
out_unique <- out[!duplicated(out$pl_name), , drop = FALSE]

fbmi_pred <- data.frame(
  pl_name = out_unique$pl_name,
  fbmi = out_unique$predicted_eqt,  # already converted to Kelvin using 10^ above
  stringsAsFactors = FALSE
)

# 2. Load existing benchmark predictions and actual values
benchmark_file <- "pl_eqt_benchmark_summary.xlsx"

predictions <- as.data.frame(
  read_excel(benchmark_file, sheet = "predictions")
)

stopifnot(
  all(c("pl_name", "actuals") %in% names(predictions)),
  !anyDuplicated(predictions$pl_name),
  !anyDuplicated(fbmi_pred$pl_name)
)

# 3. Align FBMI predictions by planet name
idx <- match(predictions$pl_name, fbmi_pred$pl_name)

if (anyNA(idx)) {
  stop("Some benchmark planets have no FBMI prediction.")
}

predictions$fbmi <- fbmi_pred$fbmi[idx]

cat("\n=== FBMI SCALE CHECK ===\n")
cat("Training target median (log10 Kelvin):", median_training_target, "\n")
cat("Benchmark actuals median (Kelvin):",
    median(as.numeric(predictions$actuals), na.rm = TRUE), "\n")
cat("FBMI predictions median (Kelvin):",
    median(predictions$fbmi, na.rm = TRUE), "\n")
if (any(!is.finite(predictions$fbmi))) {
  stop("FBMI predictions are non-finite after conversion to Kelvin.")
}

# Put pl_name and actuals first, followed by all methods
method_cols <- setdiff(names(predictions), c("pl_name", "actuals"))
method_cols <- c("fbmi", setdiff(method_cols, "fbmi"))

predictions <- predictions[
  , c("pl_name", "actuals", method_cols),
  drop = FALSE
]

# 4. Define the same error metrics as benchmark_metrics_v3
robust_rmse_trim <- 0.10

compute_metrics <- function(pred, actual, sd_actual) {
  
  pred <- suppressWarnings(as.numeric(pred))
  actual <- suppressWarnings(as.numeric(actual))
  
  ok <- is.finite(pred) & is.finite(actual)
  n <- sum(ok)
  
  result <- data.frame(
    n = n,
    MAE = NA_real_,
    MdAE = NA_real_,
    RMSE = NA_real_,
    Robust_RMSE = NA_real_,
    RMSLRE = NA_real_,
    NRMSE = NA_real_
  )
  
  if (n == 0) return(result)
  
  e <- pred[ok] - actual[ok]
  se <- e^2
  rmse <- sqrt(mean(se))
  
  result$MAE <- mean(abs(e))
  result$MdAE <- median(abs(e))
  result$RMSE <- rmse
  
  if (is.finite(sd_actual) && sd_actual > 0) {
    result$NRMSE <- rmse / sd_actual
  }
  
  # Robust RMSE: trim bottom and top 10% of squared errors
  if (n >= 3) {
    q_lo <- quantile(se, probs = robust_rmse_trim)
    q_hi <- quantile(se, probs = 1 - robust_rmse_trim)
    keep <- se >= q_lo & se <= q_hi
    
    if (any(keep)) {
      result$Robust_RMSE <- sqrt(mean(se[keep]))
    }
  }
  
  # RMSLRE: only strictly positive actual/predicted pairs
  pos <- ok & pred > 0 & actual > 0
  
  if (any(pos)) {
    log_ratio <- log(actual[pos] / pred[pos])
    result$RMSLRE <- sqrt(mean(log_ratio^2))
  }
  
  result
}

# 5. Calculate metrics for every method
actual <- suppressWarnings(as.numeric(predictions$actuals))
sy <- sd(actual[is.finite(actual)])

metrics <- do.call(rbind, lapply(method_cols, function(method) {
  result <- compute_metrics(predictions[[method]], actual, sy)
  data.frame(method = method, result, check.names = FALSE)
}))

rownames(metrics) <- NULL

metric_cols <- c(
  "MAE", "MdAE", "RMSE",
  "Robust_RMSE", "RMSLRE", "NRMSE"
)

# 6. Compare FBMI against benchmark methods
fbmi_row <- metrics[metrics$method == "fbmi", , drop = FALSE]
others <- metrics[metrics$method != "fbmi", , drop = FALSE]

pct_improvement <- function(fbmi, other) {
  if (!is.finite(fbmi) || !is.finite(other) || other == 0) {
    return(NA_real_)
  }
  (other - fbmi) / other * 100
}

vs_average <- do.call(rbind, lapply(metric_cols, function(m) {
  other_values <- others[[m]]
  
  avg_other <- if (all(is.na(other_values))) {
    NA_real_
  } else {
    mean(other_values, na.rm = TRUE)
  }
  
  data.frame(
    metric = m,
    FBMI = fbmi_row[[m]],
    others_average = avg_other,
    pct_improvement = pct_improvement(fbmi_row[[m]], avg_other)
  )
}))

vs_second_best <- do.call(rbind, lapply(metric_cols, function(m) {
  valid <- which(is.finite(others[[m]]))
  
  if (length(valid) == 0) {
    best_method <- NA_character_
    best_value <- NA_real_
  } else {
    j <- valid[which.min(others[[m]][valid])]
    best_method <- others$method[j]
    best_value <- others[[m]][j]
  }
  
  data.frame(
    metric = m,
    FBMI = fbmi_row[[m]],
    second_best_method = best_method,
    second_best = best_value,
    pct_improvement = pct_improvement(fbmi_row[[m]], best_value)
  )
}))

# 7. Export everything into a single Excel workbook
output_file <- if (Sys.getenv("FBMI_REPEAT_MODE", unset = "0") == "1") {
  paste0("pl_eqt_FBMI_benchmark_results_", run_tag, ".xlsx")
} else {
  "pl_eqt_FBMI_benchmark_results.xlsx"
}

wb <- createWorkbook()

sheets <- list(
  predictions = predictions,
  metrics = metrics,
  vs_average = vs_average,
  vs_second_best = vs_second_best
)

for (sheet_name in names(sheets)) {
  
  addWorksheet(wb, sheet_name)
  
  writeData(
    wb,
    sheet = sheet_name,
    x = sheets[[sheet_name]],
    withFilter = TRUE
  )
  
  freezePane(wb, sheet_name, firstRow = TRUE)
  
  setColWidths(
    wb,
    sheet = sheet_name,
    cols = seq_len(ncol(sheets[[sheet_name]])),
    widths = "auto"
  )
}

saveWorkbook(wb, output_file, overwrite = TRUE)

# 8. Print results to console
cat("\n========== BENCHMARK METRICS ==========\n")
print(metrics, row.names = FALSE, digits = 6)

cat("\n========== FBMI VS AVERAGE ==========\n")
print(vs_average, row.names = FALSE, digits = 6)

cat("\n========== FBMI VS SECOND BEST ==========\n")
print(vs_second_best, row.names = FALSE, digits = 6)

cat("\nSaved Excel:", normalizePath(output_file), "\n")
cat("Benchmark rows:", nrow(predictions), "\n")
cat("Methods evaluated:", length(method_cols), "\n")
cat("FBMI benchmarking complete.\n")

# Audit trail. The five-run launcher compares these items using identical(),
# so differences in posterior, tuning, or final predictions are distinguishable.
saveRDS(list(
  run_tag = run_tag,
  jags_method = JAGS_METHOD,
  chain_seeds = vapply(jags_inits, function(z) z$.RNG.seed, integer(1)),
  tune_pos = tune_pos,
  posterior_means = colMeans(mcmc_mat),
  best_params = best_params,
  predictions = out,
  metrics = metrics
), file = paste0("FBMI_repro_trace_", run_tag, ".rds"))

