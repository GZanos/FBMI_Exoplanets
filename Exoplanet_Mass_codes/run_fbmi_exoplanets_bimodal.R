# ==============================================================================
# FBMI (Fuzzy Bayesian Multiple Imputation) — optimized exoplanet runner
# Source: https://github.com/GZanos/Fuzzy_Multiple_Imputation
# Args: work_dir, optional feature_list_file, optional run_tag
# ==============================================================================
# 
args <- commandArgs(trailingOnly = TRUE)  # GC: explicit, works in fresh Rscript sessions
# work_dir <- if (length(args) >= 1) args[[1]] else getwd()
# setwd(work_dir)

work_dir <- "/Users/georgecharizanos/Desktop/Current Papers/Exoplanets/CodesGivingBaselineV2/Exoplanet_Mass_codes"
setwd(work_dir)

#setwd("~/Documents/makaleler/George/paper10/CodesGivingBaseline/Exoplanet_Mass_codes")
feature_list_file <- if (length(args) >= 2 && nzchar(args[[2]])) args[[2]] else NA_character_
run_tag <- if (length(args) >= 3 && nzchar(args[[3]])) args[[3]] else "default"
# GC: unique tag from the five-run launcher (no effect on model).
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
library(readxl)
if (!interactive() && Sys.getenv("FBMI_SKIP_DIAGNOSTICS", unset = "0") == "1") pdf(NULL)
#source("~/Documents/makaleler/George/paper11/fbmi/DBDA2E-utilities.R")

# ---- User-specified FBLIR Hyperparameter Configuration ----

# GC: taking a much larger range for parameter search improves the FBMI result by ~5.67%! So I changed the ranges.
M_VALUES <- seq(-6, 6, by = 0.2) # GC: Modified
SYMMETRY_THRESHOLDS <- c(0.1, 0.25, 0.75, 0.5, 1, 1.5, 2.5, 3, 5) # GC: Modified
K_VALUES <- seq(-6, 6, by = 0.2) # GC: Modified
UNCERTAINTY_WEIGHTS <- c(0, 0.25, 0.5, 0.75, 1, 1.5, 2) # GC: Modified
FUZZIFY_SCALES <- c(0.005, 0.025, 0.01, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8) # HD: Modified # GC: Modified

TUNE_HOLDOUT_FRAC <- 0.20

# MCMC settings
JAGS_N_CHAINS <- 4
JAGS_ADAPT <- 1500
JAGS_BURNIN <- 2000
JAGS_THIN <- 15
JAGS_SAMPLE <- 10000

id_col <- "pl_name"
target_col <- "pl_bmasse"
# GC: fix R RNG algorithm before setting the R seed.
RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
set.seed(123)

train <- read.csv("train_fbmi.csv", stringsAsFactors = FALSE)
train[[target_col]] <- suppressWarnings(as.numeric(train[[target_col]]))

# HD: Validation data is not bimodal?
validate <- read.csv("validate_fbmi.csv")
hist(log10(validate[,'true_mass']))

# HD: I couldn't replicate Figure 3:
Y_full <- train[, target_col]
hist(Y_full)

full_mass_data <- cbind(Y_full, validate[,'true_mass'])
hist(full_mass_data)

all_feature_cols <- setdiff(colnames(train), c(id_col, target_col))
for (fc in all_feature_cols) train[[fc]] <- suppressWarnings(as.numeric(train[[fc]]))

if (!is.na(feature_list_file) && file.exists(feature_list_file)) {
  feature_cols <- intersect(readLines(feature_list_file), all_feature_cols)
  feature_cols <- feature_cols[nzchar(feature_cols)]
  if (length(feature_cols) < 2) stop("Feature list too small")
} else {
  feature_cols <- all_feature_cols
}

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



# gfn_predict_matrix <- function(Xz, beta0_gfn, beta02_gfn, beta_gfn_w, sigma_gfn, fuzz_var, sym_thr, w1, delta_gfn) {
#   n <- nrow(Xz); p <- ncol(Xz)
#   Y_mean <- rep(beta0_gfn[1], n)
#   Y_var <- rep(beta0_gfn[2], n)
#   for (j in seq_len(p)) {
#     prod <- GFN.multi_vec(beta_gfn_w[j, ], Xz[, j], rep(fuzz_var, n), symmetry.threshold = sym_thr)
#     Y_mean <- Y_mean + prod[, 1]
#     Y_var <- Y_var + prod[, 2]
#   }
#   cbind(Mean = Y_mean + sigma_gfn[1], Variance = Y_var + sigma_gfn[2])
# }


gfn_predict_matrix <- function(Xz, beta0_gfn, beta02_gfn,
                               beta_gfn_w, beta2_gfn_w,
                               sigma_gfn, fuzz_var, sym_thr,
                               w1 = NULL, delta_gfn = NULL,
                               clusters) {
  Xz <- as.matrix(Xz)
  n <- nrow(Xz)
  p <- ncol(Xz)
  
  if (length(clusters) != n || anyNA(clusters) ||
      !all(clusters %in% c(1, 2))) {
    stop("clusters must contain one valid class (1 or 2) per row")
  }
  
  Y_mean <- ifelse(clusters == 1, beta0_gfn[1], beta02_gfn[1])
  Y_var <- ifelse(clusters == 1, beta0_gfn[2], beta02_gfn[2])
  
  for (j in seq_len(p)) {
    b1 <- GFN.multi_vec(beta_gfn_w[j, ], Xz[, j],
                        rep(fuzz_var, n),
                        symmetry.threshold = sym_thr)
    b2 <- GFN.multi_vec(beta2_gfn_w[j, ], Xz[, j],
                        rep(fuzz_var, n),
                        symmetry.threshold = sym_thr)
    
    Y_mean <- Y_mean + ifelse(clusters == 1, b1[, 1], b2[, 1])
    Y_var <- Y_var + ifelse(clusters == 1, b1[, 2], b2[, 2])
  }
  
  cbind(Mean = Y_mean + sigma_gfn[1],
        Variance = Y_var + sigma_gfn[2])
}


X_full_df <- train[, feature_cols, drop = FALSE]
Y_full <- train[, target_col]

hist(Y_full)

X_obs <- as.matrix(X_full_df[obs_idx, , drop = FALSE])
x_means <- colMeans(X_obs, na.rm = TRUE)
x_sds <- apply(X_obs, 2, sd, na.rm = TRUE)
x_sds[!is.finite(x_sds) | x_sds == 0] <- 1e-6
X_obs_z <- scale(X_obs, center = x_means, scale = x_sds)
Y_obs_raw <- Y_full[obs_idx]
y_mean <- mean(Y_obs_raw)
y_sd <- sd(Y_obs_raw)
if (!is.finite(y_sd) || y_sd == 0) y_sd <- 1e-6
Y_obs_z <- (Y_obs_raw - y_mean) / y_sd
P <- ncol(X_obs_z)

hist(Y_obs_raw)
summary(Y_obs_z)
hist(Y_obs_z)

#HD: Assign observed samples to two modes.
trainClass <- array(NA, length(Y_obs_raw))
trainClass[(Y_obs_z < 0)] <- 1
trainClass[!(Y_obs_z < 0)] <- 2 

# classThreshold <- 0.27
# z_ind <- ifelse(Y_obs_z < classThreshold, 1, 2) # HD: Fixed classification based on the the data. Here 2 is from the histogram where the two distributions meet.

modelString <- "
model {
  for (i in 1:N_obs) {
    z[i] ~ dcat(catprob[1:2])
    y[i] ~ dnorm(mu[i,z[i]], tau[z[i]])
    mu[i,1] <- beta01 + inprod(beta1[1:P], X[i,1:P])
    mu[i,2] <- beta02 + inprod(beta1[1:P], X[i,1:P])#mu[i,1] + delta #
    yrep[i] ~ dnorm(mu[i,z[i]], tau[z[i]])
  }
  catprob[1:2] ~ ddirch(alpha[1:2])
  alpha[1] ~ dunif(0,1) #dnorm(0, 1)T(0,) #<- 5
  alpha[2] ~ dunif(0,1) #dnorm(0, 1)T(0,) #<- 1

  eta_delta ~ dnorm(0, tau_delta)
  tau_delta ~ dgamma(1, 0.01)
  delta <- exp(eta_delta)

  beta01 ~ dnorm(0, tau_beta01)
  tau_beta01 ~ dgamma(1, 0.01)
  beta02 ~ dnorm(0, tau_beta02)
  tau_beta02 ~ dgamma(1, 0.01)
  for (j in 1:P) {
    beta1[j] ~ dnorm(0, tau_beta1[j])
    tau_beta1[j] ~ dgamma(1, 0.01) 
  }
  for (k in 1:2) {
    tau[k] ~ dgamma(1, 0.01)
    sigma[k] <- 1 / sqrt(tau[k])
  }
  sigma2_resid <- 1/(tau[1]+tau[2])
}
"

# modelString <- "
# model {
#   for (i in 1:N_obs) {
#     y[i] ~ dnorm(mu[i,trainClass[i]], tau[trainClass[i]])
#     mu[i,1] <- beta01 + inprod(beta1[1:P], X[i,1:P])
#     mu[i,2] <- mu[i,1] + delta #beta02 + inprod(beta2[1:P], X[i,1:P])#
# 
#     yrep[i] ~ dnorm(mu[i,trainClass[i]], tau[trainClass[i]])
#   }
# 
#   eta_delta ~ dnorm(0, tau_delta)
#   tau_delta ~ dgamma(1, 0.01)
#   delta <- exp(eta_delta)
# 
#   beta01 ~ dnorm(0, tau_beta01)
#   tau_beta01 ~ dgamma(1, 0.01)
#   beta02 ~ dnorm(0, tau_beta02)
#   tau_beta02 ~ dgamma(1, 0.01)
#   for (j in 1:P) {
#     beta1[j] ~ dnorm(0, tau_beta1[j])
#     tau_beta1[j] ~ dgamma(1, 0.01)
#     beta2[j] ~ dnorm(0, tau_beta2[j])
#     tau_beta2[j] ~ dgamma(1, 0.01) 
#   }
# 
#   for (k in 1:2) {
#     tau[k] ~ dgamma(1, 0.01)
#     sigma[k] <- 1 / sqrt(tau[k])
#   }
#   sigma2_resid <- 1/(tau[1]+tau[2])
# }
# "
model_file <- paste0("exoplanet_FBMI_model_", run_tag, ".txt")
writeLines(modelString, con = model_file)

# GC: exact-repeat test: use the same serial backend as the successful
# temperature reproducibility experiment.  The original parallel backend
# can be tested separately with FBMI_JAGS_METHOD=parallel.
JAGS_METHOD <- Sys.getenv("FBMI_JAGS_METHOD", unset = "rjags")
if (!JAGS_METHOD %in% c("rjags", "parallel")) {
  stop("FBMI_JAGS_METHOD must be 'rjags' or 'parallel'")
}

cat("JAGS (", run_tag, "): N=", nrow(X_obs_z), " P=", P,
    " chains=", JAGS_N_CHAINS, " adapt=", JAGS_ADAPT,
    " burnin=", JAGS_BURNIN, " thin=", JAGS_THIN, " sample=", JAGS_SAMPLE, "\n")
t0 <- proc.time()
# GC: JAGS RNG is independent of R's RNG, so seed each chain explicitly.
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
  data = list(X = as.matrix(X_obs_z), y = as.numeric(Y_obs_z), N_obs = nrow(X_obs_z), 
              P = P, trainClass = trainClass),
  n.chains = JAGS_N_CHAINS,
  adapt = JAGS_ADAPT,
  burnin = JAGS_BURNIN,
  thin = JAGS_THIN,
  sample = JAGS_SAMPLE,
  monitor = c("beta01","beta02", "beta1", "sigma", "tau_beta01", "tau_beta02", "tau_beta1", "sigma2_resid", 
              "alpha", "delta", "tau_delta", "yrep")
)
mcmc_mat <- as.matrix(as.mcmc.list(runJagsOut))
cat("JAGS done in", round((proc.time() - t0)[3] / 60, 2), "min | samples=", nrow(mcmc_mat), "\n")
# GC: save unmodified posterior draws to permit exact repeatability comparisons.
saveRDS(mcmc_mat, file = paste0("FBMI_posterior_", run_tag, ".rds"))

# summary(runJagsOut)

#HD: To check if we really fit a bimodal distribution
yFitted <- array(NA, nrow(X_obs_z))
for (i in 1:nrow(X_obs_z)){
  yFitted[i] <- mean(mcmc_mat[, paste0("yrep[", i ,"]")])
}
hist(Y_obs_z, freq = FALSE,ylim = c(0,1))
lines(density(yFitted),col = "red", lwd = 2)
#HD: To check if we really fit a bimodal distribution

# diagMCMC( codaObject=as.mcmc.list(runJagsOut) , parName="yrep" )
# alpha1 <- mean(mcmc_mat[, "alpha[1]"])
# alpha2 <- mean(mcmc_mat[, "alpha[2]"])
# alpha0 <-  alpha1 + alpha2
# 
# w1 <- alpha1/alpha0
# w2 <- alpha2/alpha0
# 
# delta <- mean(mcmc_mat[, "delta"])
# varDelta <-  var(mcmc_mat[, "delta"]) # 1/mean(mcmc_mat[, "tau_delta"]) #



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
} # GC: skip plotting diagnostics during the automated repeats.


# GC: w1 is an unused formal in gfn_predict_matrix; avoid inherited session state.
w1 <- NULL
delta_gfn <- c(0,0)#c(delta, varDelta) #

beta01_gfn <- c(mean(mcmc_mat[, "beta01"]), mean(1/mcmc_mat[, "tau_beta01"])) # HD: I changed variances here and use taubeta0
beta02_gfn <- c(mean(mcmc_mat[, "beta02"]), mean(1/mcmc_mat[, "tau_beta02"]))
beta1_gfn_matrix <- matrix(NA_real_, nrow = P, ncol = 2,
                           dimnames = list(colnames(X_obs_z), c("Mean", "Variance")))
# beta2_gfn_matrix <- matrix(NA_real_, nrow = P, ncol = 2,
#                            dimnames = list(colnames(X_obs_z), c("Mean", "Variance")))
for (j in seq_len(P)) {
  beta1_samples <- mcmc_mat[, paste0("beta1[", j, "]")]
  tau_beta1_samples <- mcmc_mat[, paste0("tau_beta1[", j, "]")]
  beta1_gfn_matrix[j, ] <- c(mean(beta1_samples), var(beta1_samples) + 0.5 * mean(1 / tau_beta1_samples))
  
  # beta2_samples <- mcmc_mat[, paste0("beta2[", j, "]")]
  # tau_beta2_samples <- mcmc_mat[, paste0("tau_beta2[", j, "]")]
  # beta2_gfn_matrix[j, ] <- c(mean(beta2_samples), var(beta2_samples) + 0.5 * mean(1 / tau_beta2_samples))
}
#HD: Why sigma_gfn has a mean of 0? Zero variance is not suitable.
sigma_gfn <- c(mean(mcmc_mat[, "sigma2_resid"]), (mean(mcmc_mat[, "sigma[1]"]) + mean(mcmc_mat[, "sigma[2]"]))/2) # (mean(mcmc_mat[, "sigma[1]"]) + mean(mcmc_mat[, "sigma[2]"]))) # sigma2resid was not out from jags 


X_full_z <- sweep(as.matrix(X_full_df), 2, x_means, FUN = "-")
X_full_z <- sweep(X_full_z, 2, x_sds, FUN = "/")
X_full_z[is.na(X_full_z)] <- 0

# Holdout indices among observed rows (positions in obs_idx)
n_tune <- max(30, floor(TUNE_HOLDOUT_FRAC * length(obs_idx)))
set.seed(98942) #243242
tune_pos <- sample.int(length(obs_idx), n_tune)
# write.csv(tune_pos, "tune_pos.csv")
# tune_pos <- as.vector(read.csv("tune_pos.csv")[-1])
# tune_pos <- tune_pos$x
tune_rows <- obs_idx[tune_pos]
X_tune_z <- X_full_z[tune_rows, , drop = FALSE]
Y_tune_raw <- Y_full[tune_rows] #HD: Model is fitted on scaled data but tuning is done on non-scaled data!
Y_tune_z <- scale(Y_tune_raw)

y_tune_mean <- mean(Y_tune_raw)
y_tune_var <- var(Y_tune_raw)

hist(Y_tune_z, freq = FALSE,ylim = c(0,1))
lines(density(yFitted),col = "red", lwd = 2)

cache_keys <- expand.grid(
  uncertainty_weight = UNCERTAINTY_WEIGHTS,
  fuzzify_variance = FUZZIFY_SCALES,
  symmetry.threshold = SYMMETRY_THRESHOLDS
)
cache <- new.env(parent = emptyenv())
cat("Caching", nrow(cache_keys), "GFN configs...\n")

set.seed(98943) # GC: fixed random starts for the original tuning K-means (algorithm unchanged)
kmeans_result <- kmeans(X_tune_z, centers = 2, nstart = 10)
clustersTune <- kmeans_result$cluster
# clustersTuneSave <- clustersTune
# clustersTune <- ifelse(clustersTune == 1, 2, ifelse(clustersTune == 2, 1, clustersTune))

# write.csv(clustersTune, "clustersTune.csv")
# clustersTune <- as.vector(read.csv("clustersTune.csv")[-1])
# clustersTune <- clustersTune$x
# library(mclust)
# gmm <- Mclust(X_tune_z, G = 2)
# clustersTune <- gmm$classification


# regData <- data.frame(y = as.numeric(trainClass)-1, x = as.matrix(X_obs_z))
# head(regData)
# model <- glm(y ~ ., data = regData, family = "binomial")
# 
# predData <- data.frame(x = as.matrix(X_tune_z))
# clustersTune <- array(NA, nrow(predData) )
# clustersTune[(predict(model, predData, type = "response") < 0.5)] <- 1
# clustersTune[!(predict(model, predData, type = "response") < 0.5)] <- 2

for (i in seq_len(nrow(cache_keys))) {
  uw <- cache_keys$uncertainty_weight[i]
  fv <- cache_keys$fuzzify_variance[i]
  st <- cache_keys$symmetry.threshold[i]
  beta1_w <- beta1_gfn_matrix
  beta1_w[, 2] <- beta1_gfn_matrix[, 2] * uw + (1 - uw) * mean(beta1_gfn_matrix[, 2])
  # beta2_w <- beta2_gfn_matrix
  # beta2_w[, 2] <- beta2_gfn_matrix[, 2] * uw + (1 - uw) * mean(beta2_gfn_matrix[, 2])
  key <- paste(c(uw, fv, st), collapse = "|")
  cache[[key]] <- gfn_predict_matrix(X_tune_z, beta01_gfn, beta02_gfn, beta1_w, beta1_w, sigma_gfn, fv, st, 
                                     w1=w1, delta_gfn=delta_gfn, clusters = clustersTune) # HD modified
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
  # pred <- pred_z * y_sd + y_mean
  pred <- pred_z * sqrt(y_tune_var) + y_tune_mean
  mae <- mean(abs(pred - Y_tune_raw), na.rm = TRUE) 
  if (is.finite(mae) && mae < best_mae) {
    best_mae <- mae
    best_params <- params
  }
}
cat("Best holdout MAE (log10):", best_mae, "\n")
print(best_params)

set.seed(98944) # GC: fixed random starts for the original prediction K-means (algorithm unchanged)
kmeans_result <- kmeans(X_full_z[miss_idx, , drop = FALSE], centers = 2, nstart = 10)
clusters <- kmeans_result$cluster
# clustersSave <- clusters
# clusters <- ifelse(clusters == 1, 2, ifelse(clusters == 2, 1, clusters))
# write.csv(clusters, "clusters.csv")
# clusters <- as.vector(read.csv("clusters.csv")[-1])
# clusters <- clusters$x

# dist_matrix <- dist(X_full_z[miss_idx, , drop = FALSE], method = "euclidean")
# hc <- hclust(dist_matrix, method = "ward.D2")
# clusters <- cutree(hc, k = 2)
# 
# library(mclust)
# gmm <- Mclust(X_full_z[miss_idx, , drop = FALSE], G = 2)
# clusters <- gmm$classification



#HD: Use the fitted model to the observed data to predict the class of the new data
# predData2 <- data.frame(x = as.matrix(X_full_z[miss_idx, , drop = FALSE]))
# predX_full_z_miss <- array(NA, nrow(predData2) )
# predX_full_z_miss[(predict(model, predData2, type = "response") < 0.5)] <- 1
# predX_full_z_miss[!(predict(model, predData2, type = "response") < 0.5)] <- 2


beta1_w_best <- beta1_gfn_matrix
beta1_w_best[, 2] <- beta1_gfn_matrix[, 2] * best_params$uncertainty_weight +
  (1 - best_params$uncertainty_weight) * mean(beta1_gfn_matrix[, 2])

# beta2_w_best <- beta2_gfn_matrix
# beta2_w_best[, 2] <- beta2_gfn_matrix[, 2] * best_params$uncertainty_weight +
#   (1 - best_params$uncertainty_weight) * mean(beta2_gfn_matrix[, 2])

Y_miss <- gfn_predict_matrix(X_full_z[miss_idx, , drop = FALSE],
                             beta01_gfn, beta02_gfn, beta1_w_best, beta1_w_best, sigma_gfn,
                             best_params$fuzzify_variance, best_params$symmetry.threshold,
                             w1=w1, delta_gfn=delta_gfn, clusters = clusters) # HD: Modified.

pred_z <- defuzzify_vec(Y_miss[, 1], Y_miss[, 2], best_params$k, best_params$m, best_params$symmetry.threshold)
pred_log <- as.numeric(pred_z) * y_sd + y_mean

out <- data.frame(
  pl_name = train[[id_col]][miss_idx],
  predicted_mass_log10 = pred_log,
  stringsAsFactors = FALSE
)


out_raw <- 10^out[,'predicted_mass_log10']
pl_bmasse <- read_excel("pl_bmasse_benchmark_summary.xlsx", sheet = "predictions")
pl_bmasse$fbmi <- out_raw

outSave <- out

# ============================================================
# FBMI BENCHMARK: PREDICTIONS + ERROR METRICS IN ONE EXCEL
# ============================================================

library(readxl)
library(openxlsx)

# 1. Prepare FBMI predictions and remove duplicate planet names
out_unique <- out[!duplicated(out$pl_name), , drop = FALSE]

fbmi_pred <- data.frame(
  pl_name = out_unique$pl_name,
  fbmi = 10^out_unique$predicted_mass_log10
)

# 2. Load existing benchmark predictions and actual values
benchmark_file <- "pl_bmasse_benchmark_summary.xlsx"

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
output_file <- "pl_bmasse_FBMI_benchmark_results.xlsx"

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
cat("FBMI complete.\n")




# ==============================================================================
# GC: Reproducibility audit (saved separately for every run_tag)
# ==============================================================================
saveRDS(list(
  run_tag = run_tag,
  jags_method = JAGS_METHOD,
  chain_seeds = vapply(jags_inits, function(z) z$.RNG.seed, integer(1)),
  tune_seed = 98942L,
  tuning_kmeans_seed = 98943L,
  prediction_kmeans_seed = 98944L,
  tune_pos = tune_pos,
  clusters_tune = clustersTune,
  clusters_missing = clusters,
  posterior_means = colMeans(mcmc_mat),
  best_params = best_params,
  predictions = out,
  metrics = metrics,
  input_md5 = tools::md5sum(c("train_fbmi.csv", "validate_fbmi.csv",
                              "pl_bmasse_benchmark_summary.xlsx")),
  session = capture.output(sessionInfo())
), file = paste0("FBMI_mass_repro_trace_", run_tag, ".rds"))
