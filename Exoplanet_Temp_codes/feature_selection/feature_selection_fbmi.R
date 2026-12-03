# ==============================================================================
# Feature selection + multicollinearity screening for FBMI (equilibrium temperatures)
# Follows Section 3.1.5 / Figs. 5-7 of Charizanos et al. (2026, Earth and Space
# Science): three selection methods, correlation matrices of the retained
# predictors, and an |r| = 0.75 pairwise screening threshold.
#
#   CIR  : backward selection with importance ranking  (caret::rfe, rfFuncs)
#   CNRF : selection by filtering                      (caret::sbf, rfSBF)
#   LNRF : regression subset selection                 (leaps::regsubsets)
#
# Outputs (in OUT_DIR):
#   Fig5_corr_all_features.(png|pdf)   correlation matrix of all candidates
#   Fig6_corr_CIR_CNRF.(png|pdf)       correlation matrices for CIR and CNRF
#   Fig7_corr_LNRF.(png|pdf)           correlation matrix for LNRF
#   Fig8_corr_final_selected.(png|pdf) correlation matrix of the final set
#   CIR_rfe_profile.png                CV RMSE vs. subset size for CIR
#   feature_selection_summary.csv      per-method sets, max |r|, pairs > 0.75
#   high_correlation_pairs_all.csv     all candidate pairs with |r| > 0.75
#   selected_features.txt              final feature list (one per line)
#   train_fbmi_selected.csv            id + target + final features only
# ==============================================================================

# setwd("~/Desktop/Current Papers/Exoplanets/CodesGivingBaselineV2/Exoplanet_Temp_codes")

req <- c("caret", "randomForest", "leaps", "mgcv", "ggplot2", "ggcorrplot", "patchwork")
to_install <- setdiff(req, rownames(installed.packages()))
if (length(to_install)) {
  options(repos = c(CRAN = "https://cloud.r-project.org"))
  install.packages(to_install, dependencies = TRUE)
}
suppressPackageStartupMessages({
  library(caret)
  library(randomForest)
  library(leaps)
  library(mgcv)
  library(ggplot2)
  library(ggcorrplot)
  library(patchwork)
})

# ---- Configuration ----
# The full-feature file is preferred from archives/ so that re-running after
# train_fbmi.csv has been replaced by the selected subset still starts from all features.
TRAIN_FILE <- c(file.path("archives", "train_fbmi.csv"), "train_fbmi.csv")
TRAIN_FILE <- TRAIN_FILE[file.exists(TRAIN_FILE)][1]
if (is.na(TRAIN_FILE)) stop("train_fbmi.csv not found")
OUT_DIR <- "feature_selection"
id_col <- "pl_name"
target_col <- "pl_eqt"

CORR_THRESHOLD <- 0.75        # Kutner et al. (2005); Dormann et al. (2013)
CV_FOLDS <- 10
CV_REPEATS <- 3
RF_NTREE <- 300
RFE_SIZES <- c(2:10, 12, 15, 20, 25)
SBF_ALPHA <- 0.05             # filter keeps predictors with p-value <= SBF_ALPHA
LEAPS_CRITERION <- "bic"      # "bic", "cp" or "adjr2"
FINAL_METHOD <- "LNRF"        # "auto", "CIR", "CNRF" or "LNRF"
SEED <- 123

dir.create(OUT_DIR, showWarnings = FALSE)

# ---- Data: only rows with an observed target are used for selection ----
train <- read.csv(TRAIN_FILE, stringsAsFactors = FALSE, check.names = FALSE)
train[[target_col]] <- suppressWarnings(as.numeric(train[[target_col]]))
feature_cols <- setdiff(colnames(train), c(id_col, target_col))
for (fc in feature_cols) train[[fc]] <- suppressWarnings(as.numeric(train[[fc]]))

obs <- train[!is.na(train[[target_col]]), , drop = FALSE]
obs <- obs[complete.cases(obs[, feature_cols]), , drop = FALSE]

# Constant columns cannot be correlated or ranked
nzv <- nearZeroVar(obs[, feature_cols], names = TRUE, freqCut = 1000, uniqueCut = 0)
feature_cols <- setdiff(feature_cols, nzv)

X <- obs[, feature_cols, drop = FALSE]
y <- obs[[target_col]]
P <- ncol(X)
cat("Feature selection on", nrow(X), "observed rows and", P, "candidate features\n")
if (length(nzv)) cat("Dropped constant features:", paste(nzv, collapse = ", "), "\n")

# ---- Helpers ----
corr_summary <- function(vars) {
  if (length(vars) < 2) return(list(max_abs_r = NA_real_, n_pairs = 0L, pairs = ""))
  cm <- cor(X[, vars, drop = FALSE])
  cm[lower.tri(cm, diag = TRUE)] <- NA
  hit <- which(abs(cm) > CORR_THRESHOLD, arr.ind = TRUE)
  pairs <- if (nrow(hit)) {
    paste(sprintf("%s~%s (%.3f)", rownames(cm)[hit[, 1]], colnames(cm)[hit[, 2]], cm[hit]),
          collapse = "; ")
  } else ""
  list(max_abs_r = max(abs(cm), na.rm = TRUE), n_pairs = nrow(hit), pairs = pairs)
}

plot_corr <- function(vars, title) {
  cm <- cor(X[, vars, drop = FALSE])
  lab_size <- if (length(vars) > 20) 1.6 else if (length(vars) > 10) 2.4 else 3
  ggcorrplot(cm, method = "circle", type = "full", lab = TRUE, lab_size = lab_size,
             colors = c("blue", "white", "red"), legend.title = "Corr",
             title = title, tl.cex = if (length(vars) > 20) 7 else 10,
             outline.color = "grey85") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
}

save_plot <- function(p, name, width, height) {
  ggsave(file.path(OUT_DIR, paste0(name, ".png")), p, width = width, height = height, dpi = 300)
  ggsave(file.path(OUT_DIR, paste0(name, ".pdf")), p, width = width, height = height)
}

# ---- Fig. 5: correlations among all candidate features ----
save_plot(plot_corr(feature_cols, "All candidate features"),
          "Fig5_corr_all_features", width = 13, height = 12)

cm_all <- cor(X)
cm_all[lower.tri(cm_all, diag = TRUE)] <- NA
hit <- which(abs(cm_all) > CORR_THRESHOLD, arr.ind = TRUE)
high_pairs <- data.frame(var1 = rownames(cm_all)[hit[, 1]], var2 = colnames(cm_all)[hit[, 2]],
                         r = cm_all[hit])
high_pairs <- high_pairs[order(-abs(high_pairs$r)), ]
write.csv(high_pairs, file.path(OUT_DIR, "high_correlation_pairs_all.csv"), row.names = FALSE)
cat("Candidate pairs with |r| >", CORR_THRESHOLD, ":", nrow(high_pairs), "\n")

# ---- CIR: backward selection with importance ranking ----
set.seed(SEED)
cir_fit <- rfe(
  x = X, y = y,
  sizes = RFE_SIZES[RFE_SIZES < P],
  rfeControl = rfeControl(functions = rfFuncs, method = "repeatedcv",
                          number = CV_FOLDS, repeats = CV_REPEATS),
  ntree = RF_NTREE
)
cir_vars <- predictors(cir_fit)
cat("CIR selected", length(cir_vars), ":", paste(cir_vars, collapse = ", "), "\n")

ggsave(file.path(OUT_DIR, "CIR_rfe_profile.png"),
       ggplot(cir_fit, metric = "RMSE") + theme_bw() + ggtitle("CIR: CV RMSE by subset size"),
       width = 7, height = 4.5, dpi = 300)

# Importance ranking of all candidates (first RFE fit, averaged over resamples);
# used to decide which member of a collinear pair to keep.
imp_all <- cir_fit$variables[cir_fit$variables$Variables == P, ]
importance_rank <- tapply(imp_all$Overall, imp_all$var, mean)
importance_rank <- names(sort(importance_rank, decreasing = TRUE))

# ---- CNRF: selection by filtering ----
# caret's default regression scorer needs the 'gam' package; mgcv is used instead.
# sbf applies the scorer to one predictor column at a time.
sbf_score <- function(x, y) {
  p <- tryCatch({
    if (length(unique(x)) >= 10) {
      summary(mgcv::gam(y ~ s(x, k = 5)))$s.table[1, "p-value"]
    } else {
      anova(lm(y ~ x))[1, "Pr(>F)"]
    }
  }, error = function(e) 1)
  if (is.finite(p)) p else 1
}
sbf_funcs <- rfSBF
sbf_funcs$score <- sbf_score
sbf_funcs$filter <- function(score, x, y) score <= SBF_ALPHA

set.seed(SEED)
cnrf_fit <- sbf(
  x = X, y = y,
  sbfControl = sbfControl(functions = sbf_funcs, method = "repeatedcv",
                          number = CV_FOLDS, repeats = CV_REPEATS),
  ntree = RF_NTREE
)
cnrf_vars <- cnrf_fit$optVariables
cat("CNRF selected", length(cnrf_vars), ":", paste(cnrf_vars, collapse = ", "), "\n")

# ---- LNRF: regression subset selection ----
lnrf_fit <- regsubsets(x = as.matrix(X), y = y, nvmax = P,
                       method = "exhaustive", really.big = TRUE)
lnrf_sum <- summary(lnrf_fit)
best_size <- switch(LEAPS_CRITERION,
                    bic = which.min(lnrf_sum$bic),
                    cp = which.min(lnrf_sum$cp),
                    adjr2 = which.max(lnrf_sum$adjr2))
lnrf_vars <- setdiff(names(coef(lnrf_fit, best_size)), "(Intercept)")
cat("LNRF selected", length(lnrf_vars), "(", LEAPS_CRITERION, "):",
    paste(lnrf_vars, collapse = ", "), "\n")

png(file.path(OUT_DIR, "LNRF_criterion_profile.png"), width = 7, height = 4.5,
    units = "in", res = 300)
crit <- switch(LEAPS_CRITERION, bic = lnrf_sum$bic, cp = lnrf_sum$cp, adjr2 = lnrf_sum$adjr2)
plot(seq_along(crit), crit, type = "b", pch = 19, xlab = "Number of predictors",
     ylab = toupper(LEAPS_CRITERION), main = "LNRF: subset selection criterion")
points(best_size, crit[best_size], col = "red", pch = 19, cex = 1.6)
dev.off()

# ---- Figs. 6 and 7: correlation matrices of retained predictors ----
p_cir <- plot_corr(cir_vars, "CIR")
p_cnrf <- plot_corr(cnrf_vars, "CNRF")
p_lnrf <- plot_corr(lnrf_vars, "LNRF")

n6 <- c(length(cir_vars), length(cnrf_vars))
save_plot(p_cir + p_cnrf + plot_layout(widths = n6), "Fig6_corr_CIR_CNRF",
          width = 4 + 0.45 * sum(n6), height = 3 + 0.45 * max(n6))
save_plot(p_lnrf, "Fig7_corr_LNRF",
          width = max(6, 0.45 * length(lnrf_vars) + 3), height = max(5, 0.4 * length(lnrf_vars) + 3))

# ---- Correlation screening and final set ----
# Greedy pruning in importance order: a feature is kept only if
# |r| <= CORR_THRESHOLD with every feature already kept.
prune_collinear <- function(vars) {
  ordered <- c(intersect(importance_rank, vars), setdiff(vars, importance_rank))
  kept <- character(0)
  for (v in ordered) {
    if (!length(kept) || all(abs(cor(X[[v]], X[, kept, drop = FALSE])) <= CORR_THRESHOLD)) {
      kept <- c(kept, v)
    }
  }
  kept
}

sets <- list(CIR = cir_vars, CNRF = cnrf_vars, LNRF = lnrf_vars)
cv_rmse <- c(CIR = min(cir_fit$results$RMSE),
             CNRF = cnrf_fit$results$RMSE,
             LNRF = NA_real_)

summary_tbl <- do.call(rbind, lapply(names(sets), function(m) {
  cs <- corr_summary(sets[[m]])
  pruned <- prune_collinear(sets[[m]])
  data.frame(method = m,
             n_features = length(sets[[m]]),
             cv_rmse = cv_rmse[[m]],
             max_abs_r = cs$max_abs_r,
             n_pairs_above_threshold = cs$n_pairs,
             passes_screen = cs$n_pairs == 0,
             features = paste(sets[[m]], collapse = ", "),
             pairs_above_threshold = cs$pairs,
             n_after_pruning = length(pruned),
             features_after_pruning = paste(pruned, collapse = ", "),
             stringsAsFactors = FALSE)
}))
write.csv(summary_tbl, file.path(OUT_DIR, "feature_selection_summary.csv"), row.names = FALSE)
print(summary_tbl[, c("method", "n_features", "cv_rmse", "max_abs_r",
                      "n_pairs_above_threshold", "n_after_pruning")], row.names = FALSE)

# "auto": the largest set that already passes the screen (as in the paper);
# otherwise the largest set after pruning, ties broken by lower max |r|.
if (FINAL_METHOD == "auto") {
  passing <- summary_tbl[summary_tbl$passes_screen, ]
  if (nrow(passing)) {
    final_method <- passing$method[which.max(passing$n_features)]
  } else {
    pruned_r <- vapply(summary_tbl$features_after_pruning, function(s)
      corr_summary(strsplit(s, ", ")[[1]])$max_abs_r, numeric(1))
    final_method <- summary_tbl$method[order(-summary_tbl$n_after_pruning, pruned_r)[1]]
  }
} else {
  final_method <- FINAL_METHOD
}
final_vars <- prune_collinear(sets[[final_method]])
if (length(final_vars) < 2) stop("Final feature set has fewer than 2 features")

dropped <- setdiff(sets[[final_method]], final_vars)
cat("\nFinal set from", final_method, "(", length(final_vars), "features ):",
    paste(final_vars, collapse = ", "), "\n")
if (length(dropped)) cat("Removed for |r| >", CORR_THRESHOLD, ":", paste(dropped, collapse = ", "), "\n")
cat("Max |r| in final set:", round(corr_summary(final_vars)$max_abs_r, 3), "\n")

save_plot(plot_corr(final_vars, paste0("Final (", final_method, ", |r| <= ", CORR_THRESHOLD, ")")),
          "Fig8_corr_final_selected",
          width = max(6, 0.45 * length(final_vars) + 3), height = max(5, 0.4 * length(final_vars) + 3))

# ---- (B) Reduced training data: all rows, including those to be imputed ----
writeLines(final_vars, file.path(OUT_DIR, "selected_features.txt"))
train_sel <- train[, c(id_col, target_col, final_vars)]
write.csv(train_sel, file.path(OUT_DIR, "train_fbmi_selected.csv"), row.names = FALSE)
cat("Saved", file.path(OUT_DIR, "train_fbmi_selected.csv"), "with", nrow(train_sel), "rows and",
    length(final_vars), "features\n")
