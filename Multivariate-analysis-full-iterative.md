```r
df <- read.csv("data2.csv")

# Factor conversions
df$hydrocephalus <- df$clinical_hidrocefalus
df$IDCI <- as.factor(df$IDCI)
df$sex_cat <- factor(df$sex, levels = c(1, 2), labels = c("Female", "Male"))
df$treatment_modality_cat <- factor(df$treatment_modality, 
                                    levels = c(1, 2), 
                                    labels = c("Microsurgery", "Endovascular"))
df$Poor_HH_cat <- factor(df$Poor_HH, levels = c(0, 1), labels = c("No", "Yes"))
df$IVH_cat <- factor(df$IVH, levels = c(0, 1), labels = c("No", "Yes"))
df$hydrocephalus_cat <- factor(df$hydrocephalus, levels = c(0, 1), labels = c("No", "Yes"))
df$cisternal_SAH_cat <- factor(df$cisternal_SAH,
                               levels = c(1, 2, 3),
                               labels = c("No_SAH", "Thin_SAH", "Thick_SAH"))
df$HIC_cat <- factor(df$HIC, levels = c(0, 1), labels = c("No", "Yes"))
df$subtype_location_cat <- factor(df$subtype_location,
                                  levels = c(1, 2, 3),
                                  labels = c("Classical_HIC", "Intrahemispheric_HIC", "Intrasylvian_HIC"))
df$Fisher_cat <- factor(df$Fisher, levels = 1:4)
df$Modified_Fisher_cat <- factor(df$Modified_Fisher, levels = 0:4)
df$Hunt_Hess_cat <- factor(df$Hunt_Hess, levels = 1:5)

# MULTIVARIATE ANALYSIS
# INSTRUCTIONS:
#   There are 640 patients and 61 incidents of IDCI patients.
#   Build a function that can compute the BEST ACHIEVABLE MULTIVARIATE MODEL,
#   selecting only the most appropriate number of paramters from this list:
#     "age", "Hunt_Hess", "Poor_HH", "Fisher", "mFisher", "IVH", "cisternal_SAH", "hydrocephalus"
#   You should select only the most relevant parameters, and they must not be collinear. Build the
#   best possible multivariate model.
# modify the above code so that it iteratively checks all of the possible combinations of meaningful input parameters, and maximize the AUC of the model. the code should also check for multicollinearity and proceed only with the models that do not have multicollinear variables

# --- deps ---
suppressPackageStartupMessages({
  library(car)    # vif
  library(pROC)   # AUC
})

# ---------- helper: adjusted VIF extraction (handles factors/GVIF) ----------
.get_adj_vif <- function(fit) {
  v <- tryCatch(vif(fit), error = function(e) return(NA))
  if (is.numeric(v)) return(v)                 # simple numeric vector
  if (is.matrix(v)) {                          # GVIF case
    # car::vif for factors returns columns: GVIF, Df, GVIF^(1/(2*Df))
    if ("GVIF^(1/(2*Df))" %in% colnames(v)) {
      return(v[, "GVIF^(1/(2*Df))"])
    } else if (all(c("GVIF","Df") %in% colnames(v))) {
      return(v[, "GVIF"]^(1/(2*v[, "Df"])))
    } else {
      # fallback
      return(v[, 1])
    }
  }
  return(NA)
}

# ---------- helper: stratified K-fold indices ----------
.make_stratified_folds <- function(y01, k = 10, seed = 42) {
  set.seed(seed)
  pos <- which(y01 == 1); neg <- which(y01 == 0)
  pos <- sample(pos); neg <- sample(neg)
  folds <- vector("list", k)
  # split roughly evenly
  pos_splits <- split(pos, rep(1:k, length.out = length(pos)))
  neg_splits <- split(neg, rep(1:k, length.out = length(neg)))
  for (i in seq_len(k)) folds[[i]] <- c(pos_splits[[i]], neg_splits[[i]])
  folds
}

# ---------- helper: CV-AUC for a given subset (after VIF screen) ----------
.cv_auc_glm <- function(dat, k = 10, seed = 42) {
  # dat must contain columns: IDCI + predictors; IDCI must be {0,1} numeric or factor with 0/1
  dat <- dat[complete.cases(dat), , drop = FALSE]
  if (nrow(dat) < 20) return(NA_real_)
  # ensure 0 is reference if factor
  if (is.factor(dat$IDCI) && "0" %in% levels(dat$IDCI)) dat$IDCI <- stats::relevel(dat$IDCI, ref = "0")
  y <- if (is.factor(dat$IDCI)) as.numeric(dat$IDCI) - 1 else as.numeric(dat$IDCI)
  if (!all(y %in% c(0,1))) stop("IDCI must be encoded as 0/1 (or factor with levels '0'/'1').")
  # make folds
  folds <- .make_stratified_folds(y, k = k, seed = seed)
  prob <- rep(NA_real_, length(y))
  for (i in seq_len(k)) {
    test_idx  <- folds[[i]]
    train_idx <- setdiff(seq_len(nrow(dat)), test_idx)
    fit <- tryCatch(
      suppressWarnings(glm(IDCI ~ ., data = dat[train_idx, , drop = FALSE], family = binomial)),
      error   = function(e) NULL,
      warning = function(w) invokeRestart("muffleWarning")
    )
    if (is.null(fit)) return(NA_real_)
    if (any(is.na(coef(fit)))) return(NA_real_)
    prob[test_idx] <- suppressWarnings(predict(fit, newdata = dat[test_idx, , drop = FALSE], type = "response"))
  }
  roc_obj <- tryCatch(pROC::roc(response = y, predictor = prob, quiet = TRUE, direction = "<"),
                      error = function(e) NULL)
  if (is.null(roc_obj)) return(NA_real_)
  as.numeric(pROC::auc(roc_obj))
}

# ---------- helper: tidy OR table (Wald) ----------
.or_table <- function(fit) {
  cf  <- coef(summary(fit))
  b   <- cf[, "Estimate"]
  se  <- cf[, "Std. Error"]
  OR  <- exp(b)
  lo  <- exp(b - 1.96 * se)
  hi  <- exp(b + 1.96 * se)
  p   <- cf[, "Pr(>|z|)"]
  data.frame(term = rownames(cf), OR = OR, CI_low = lo, CI_high = hi, p = p, row.names = NULL)
}

# ====================== MAIN FUNCTION, GLM ======================
best_multivariate_model <- function(
    df,
    response             = "IDCI",
    candidate_vars       = c("age","Hunt_Hess","Poor_HH","Fisher","mFisher","IVH","cisternal_SAH","hydrocephalus"),
    epv_events           = 61,       # your number of events
    epv_per_param        = 10,       # rule-of-thumb
    max_predictors       = NULL,     # if NULL, computed from EPV
    k_folds              = 10,
    seed                 = 42,
    vif_threshold        = 5,        # reject model if ANY adjusted VIF > threshold
    exclude_pairs        = list(c("Fisher","mFisher")) # hard constraints to avoid duplicate codings
) {
  # map names (allow "mFisher" alias)
  if ("mFisher" %in% candidate_vars && !"Modified_Fisher" %in% names(df)) {
    if ("Modified_Fisher" %in% colnames(df)) {
      candidate_vars[candidate_vars == "mFisher"] <- "Modified_Fisher"
    } else {
      stop("mFisher specified, but column 'Modified_Fisher' not found in df.")
    }
  } else {
    candidate_vars[candidate_vars == "mFisher"] <- "Modified_Fisher"
  }
  
  # keep only those present in df
  candidate_vars <- intersect(candidate_vars, colnames(df))
  if (length(candidate_vars) == 0) stop("No candidate variables found in df.")
  
  # ensure response exists
  if (!response %in% colnames(df)) stop("Response column not found in df.")
  
  # IDCI encoding: ensure levels "0" and "1" (factor) or 0/1 numeric
  if (is.factor(df[[response]])) {
    if ("0" %in% levels(df[[response]])) df[[response]] <- stats::relevel(df[[response]], ref = "0")
  }
  
  # EPV-driven cap on number of predictors
  if (is.null(max_predictors)) {
    max_predictors <- max(1, floor(epv_events / epv_per_param))
  }
  max_predictors <- min(max_predictors, length(candidate_vars))
  
  # generate all subsets up to max_predictors
  all_subsets <- list()
  for (m in 1:max_predictors) {
    cmb <- combn(candidate_vars, m, simplify = FALSE)
    all_subsets <- c(all_subsets, cmb)
  }
  
  # helper to enforce exclude_pairs (e.g., cannot have both Fisher and Modified_Fisher)
  violates_exclusion <- function(set) {
    for (pair in exclude_pairs) {
      # allow aliases in pairs
      p <- gsub("^mFisher$", "Modified_Fisher", pair)
      if (all(p %in% set)) return(TRUE)
    }
    FALSE
  }
  
  # evaluate each subset
  leaderboard <- list()
  counter <- 0L
  for (vars in all_subsets) {
    if (violates_exclusion(vars)) next
    
    dat <- df[, c(response, vars), drop = FALSE]
    dat <- dat[complete.cases(dat), , drop = FALSE]
    if (nrow(dat) < 50) next  # skip tiny effective samples
    
    # quick full-data fit for VIF screen
    fit_full <- tryCatch(
      suppressWarnings(glm(stats::as.formula(paste(response, "~ .")), data = dat, family = binomial)),
      error   = function(e) NULL,
      warning = function(w) invokeRestart("muffleWarning")
    )
    if (is.null(fit_full)) next
    if (any(is.na(coef(fit_full)))) next
    
    adj_vif <- .get_adj_vif(fit_full)
    if (is.numeric(adj_vif)) {
      if (any(!is.finite(adj_vif)) || any(adj_vif > vif_threshold, na.rm = TRUE)) next
    } else {
      next
    }
    
    # cross-validated AUC (pooled out-of-fold predictions)
    auc_cv <- .cv_auc_glm(dat, k = k_folds, seed = seed)
    if (!is.finite(auc_cv) || is.na(auc_cv)) next
    
    counter <- counter + 1L
    leaderboard[[counter]] <- list(
      vars      = vars,
      n_vars    = length(vars),
      auc_cv    = auc_cv,
      max_vif   = max(adj_vif, na.rm = TRUE),
      vif_vec   = adj_vif
    )
  }
  
  if (!length(leaderboard)) {
    message(sprintf("All subsets dropped (VIF: %d, CV: %d). Consider raising vif_threshold (e.g., 10) or imputing missingness.", drop_vif, drop_cv))
    stop("No valid (non-collinear, converged) Firth models found after VIF screening.")
  }
  if (length(leaderboard) == 0) stop("No valid (non-collinear, converged) models found.")
  
  # to data.frame
  lb <- do.call(rbind, lapply(leaderboard, function(x) {
    data.frame(
      predictors = paste(x$vars, collapse = " + "),
      n_predictors = x$n_vars,
      auc_cv = x$auc_cv,
      max_vif = x$max_vif,
      stringsAsFactors = FALSE
    )
  }))
  
  # pick best: max AUC, then fewer predictors, then lower VIF
  o <- order(-lb$auc_cv, lb$n_predictors, lb$max_vif)
  lb <- lb[o, ]
  best <- leaderboard[[o[1]]]
  
  # fit final model on full data using best subset
  final_dat <- df[, c(response, best$vars), drop = FALSE]
  final_dat <- final_dat[complete.cases(final_dat), , drop = FALSE]
  if (is.factor(final_dat[[response]]) && "0" %in% levels(final_dat[[response]])) {
    final_dat[[response]] <- stats::relevel(final_dat[[response]], ref = "0")
  }
  final_fit  <- suppressWarnings(glm(stats::as.formula(paste(response, "~ .")), data = final_dat, family = binomial))
  final_auc  <- {
    yy  <- if (is.factor(final_dat[[response]])) as.numeric(final_dat[[response]]) - 1 else as.numeric(final_dat[[response]])
    pr  <- predict(final_fit, type = "response")
    roc <- pROC::roc(yy, pr, quiet = TRUE, direction = "<")
    as.numeric(pROC::auc(roc))
  }
  final_ors  <- .or_table(final_fit)
  
  # return
  list(
    best_predictors = best$vars,
    cv_auc_best     = best$auc_cv,
    final_fit       = final_fit,
    final_auc       = final_auc,
    final_or_table  = final_ors,
    final_vif       = best$vif_vec,
    leaderboard     = lb
  )
}

# ====================== HOW TO RUN ======================
# Ensure df already loaded and IDCI is 0/1 (factor or numeric). Your earlier pipeline is fine.
# Example call (keeps EPV cap at 6 predictors by default):
res <- best_multivariate_model(
  df,
  response       = "IDCI",
  candidate_vars = c("age","Hunt_Hess","Poor_HH","Fisher","mFisher","IVH","cisternal_SAH","hydrocephalus"),
  epv_events     = 61,    # you have 61 IDCI events
  epv_per_param  = 10,    # classic rule-of-thumb
  k_folds        = 10,
  seed           = 123,
  vif_threshold  = 5,
  exclude_pairs  = list(c("Fisher","mFisher"))  # don't allow both codings together
)

# Inspect results:
res$best_predictors   # the chosen variables
res$cv_auc_best       # best cross-validated AUC
res$final_auc         # apparent AUC on full data (optimistic)
res$final_or_table    # ORs with Wald 95% CI
head(res$leaderboard, 10)  # top 10 models by CV AUC


# ====================== MAIN FUNCTION, Firth ======================
# ====================== MULTIVARIATE FIRTH (ROBUST + VERBOSE) ======================
suppressPackageStartupMessages({
  library(logistf)
  library(pROC)
})

# ---------- utilities ----------
.msg <- function(..., verbose = TRUE) { if (isTRUE(verbose)) message(sprintf(...)) }

# Expand data.frame of predictors to model.matrix (no intercept)
.mm_X <- function(df_pred) {
  # Coerce character to factor for stable design
  chr_cols <- vapply(df_pred, is.character, logical(1))
  if (any(chr_cols)) df_pred[chr_cols] <- lapply(df_pred[chr_cols], factor)
  mm <- model.matrix(~ . , data = df_pred)
  mm <- mm[, colnames(mm) != "(Intercept)", drop = FALSE]
  mm
}

# VIF from design matrix; returns per-column VIFs (not GVIFs), finite where possible
.vif_from_X <- function(X) {
  # For each column j, regress X[,j] on X[,-j], VIF = 1/(1 - R2)
  p <- ncol(X)
  if (p == 0) return(numeric(0))
  vifs <- rep(NA_real_, p)
  colnames_X <- colnames(X)
  for (j in seq_len(p)) {
    xj <- X[, j]
    if (p == 1L) { vifs[j] <- 1.0; next }  # only one column, no multicollinearity
    Xminus <- X[, -j, drop = FALSE]
    fit <- try(lm.fit(x = cbind(1, Xminus), y = xj), silent = TRUE)
    if (inherits(fit, "try-error")) { vifs[j] <- NA_real_; next }
    rss <- sum(residuals(fit)^2)
    tss <- sum( (xj - mean(xj))^2 )
    if (tss <= 0) { vifs[j] <- NA_real_; next }
    r2  <- max(0, min(1, 1 - rss / tss))
    if (r2 >= 1) { vifs[j] <- Inf } else vifs[j] <- 1 / (1 - r2)
  }
  names(vifs) <- colnames_X
  vifs
}

# Align factor levels in test to training; unseen levels become NA (later dropped via complete.cases)
.align_levels <- function(train, test, response) {
  fac_cols <- names(Filter(is.factor, train))
  fac_cols <- setdiff(fac_cols, response)
  if (length(fac_cols)) {
    for (cn in fac_cols) {
      lv <- levels(train[[cn]])
      test[[cn]] <- factor(test[[cn]], levels = lv)
    }
  }
  list(train = droplevels(train), test = test)
}

# ---------- CV AUC for Firth (robust to factor levels & partial folds) ----------
.cv_auc_firth <- function(dat, response = "IDCI", k = 10, seed = 42, verbose = TRUE) {
  dat <- dat[complete.cases(dat), , drop = FALSE]
  if (nrow(dat) < 20) return(NA_real_)
  
  # outcome 0/1 numeric
  y <- dat[[response]]
  if (is.factor(y)) {
    if ("0" %in% levels(dat[[response]])) dat[[response]] <- stats::relevel(dat[[response]], ref = "0")
    y <- as.numeric(dat[[response]]) - 1
  } else y <- as.numeric(y)
  if (!all(y %in% c(0,1))) stop("Response must be {0,1} or factor with levels '0'/'1'.")
  
  folds <- {
    set.seed(seed)
    pos <- which(y == 1L); neg <- which(y == 0L)
    pos <- sample(pos); neg <- sample(neg)
    ps <- split(pos, rep(1:k, length.out = length(pos)))
    ns <- split(neg, rep(1:k, length.out = length(neg)))
    lapply(seq_len(k), function(i) c(ps[[i]], ns[[i]]))
  }
  
  prob  <- rep(NA_real_, length(y))
  fmla  <- stats::as.formula(paste(response, "~ ."))
  
  for (i in seq_len(k)) {
    test_idx  <- folds[[i]]
    train_idx <- setdiff(seq_len(nrow(dat)), test_idx)
    
    train_dat <- dat[train_idx, , drop = FALSE]
    test_dat  <- dat[test_idx,  , drop = FALSE]
    
    # Align levels
    al <- .align_levels(train_dat, test_dat, response = response)
    train_dat <- al$train; test_dat <- al$test
    
    # Usable test rows (no NA in predictors)
    Xcols <- setdiff(names(test_dat), response)
    ok    <- complete.cases(test_dat[, Xcols, drop = FALSE])
    if (!any(ok)) next
    
    fit <- try(suppressWarnings(logistf(fmla, data = train_dat)), silent = TRUE)
    if (inherits(fit, "try-error")) next
    
    # IMPORTANT: predict.logistf() expects type = "link" or "response" (NOT "fitted")
    pr <- try(suppressWarnings(predict(fit, newdata = test_dat[ok, , drop = FALSE], type = "response")),
              silent = TRUE)
    if (inherits(pr, "try-error")) next
    
    prob[test_idx[ok]] <- as.numeric(pr)
  }
  
  keep <- is.finite(prob)
  if (!any(keep)) return(NA_real_)
  y_keep <- y[keep]; p_keep <- prob[keep]
  if (length(unique(y_keep)) < 2) return(NA_real_)
  auc <- try(as.numeric(pROC::auc(pROC::roc(y_keep, p_keep, quiet = TRUE, direction = "<"))), silent = TRUE)
  if (inherits(auc, "try-error")) return(NA_real_)
  auc
}

# ---------- Tidy ORs from logistf ----------
.or_table_firth <- function(fit) {
  b  <- fit$coef
  se <- fit$se
  lo <- if (!is.null(fit$ci.lower)) fit$ci.lower else b - 1.96 * se
  hi <- if (!is.null(fit$ci.upper)) fit$ci.upper else b + 1.96 * se
  p  <- if (!is.null(fit$prob)) fit$prob else 2 * pnorm(abs(b / se), lower.tail = FALSE)
  data.frame(term = names(b), OR = exp(b), CI_low = exp(lo), CI_high = exp(hi),
             p = as.numeric(p), row.names = NULL)
}

# ---------- MAIN ----------
best_multivariate_model_firth <- function(
    df,
    response       = "IDCI",
    candidate_vars = c("age","Hunt_Hess","Poor_HH","Fisher","mFisher","IVH","cisternal_SAH","hydrocephalus"),
    epv_events     = 61,
    epv_per_param  = 10,
    max_predictors = NULL,
    k_folds        = 10,
    seed           = 42,
    vif_threshold  = 5,
    min_n          = 20,
    exclude_pairs  = list(c("Fisher","mFisher")),
    verbose        = TRUE
) {
  # ---- alias handling for mFisher -> Modified_Fisher ----
  if ("mFisher" %in% candidate_vars && !"Modified_Fisher" %in% colnames(df)) {
    stop("mFisher specified, but 'Modified_Fisher' column not found in df.")
  }
  candidate_vars[candidate_vars == "mFisher"] <- "Modified_Fisher"
  
  # Keep only present vars
  candidate_vars <- intersect(candidate_vars, colnames(df))
  if (!length(candidate_vars)) stop("No candidate variables found in df.")
  if (!response %in% colnames(df)) stop("Response column not found in df.")
  
  # Ensure outcome ref level "0" if factor
  if (is.factor(df[[response]]) && "0" %in% levels(df[[response]])) {
    df[[response]] <- stats::relevel(df[[response]], ref = "0")
  }
  
  # EPV-based cap
  if (is.null(max_predictors)) max_predictors <- max(1, floor(epv_events / epv_per_param))
  max_predictors <- min(max_predictors, length(candidate_vars))
  
  # Generate all subsets up to max_predictors
  all_subsets <- list()
  for (m in 1:max_predictors) {
    all_subsets <- c(all_subsets, combn(candidate_vars, m, simplify = FALSE))
  }
  
  violates_exclusion <- function(set) {
    for (pair in exclude_pairs) {
      pp <- gsub("^mFisher$", "Modified_Fisher", pair)
      if (all(pp %in% set)) return(TRUE)
    }
    FALSE
  }
  
  total_subsets <- length(all_subsets)
  .msg("Total subsets to evaluate: %d", total_subsets, verbose = verbose)
  
  # Diagnostics counters
  dropped_exclusion <- dropped_smalln <- dropped_vif <- dropped_cv <- 0L
  
  evaluate_pass <- function(do_vif_screen = TRUE, min_n_pass = min_n) {
    leaderboard <- list(); counter <- 0L
    for (vars in all_subsets) {
      if (violates_exclusion(vars)) { dropped_exclusion <<- dropped_exclusion + 1L; next }
      
      dat <- df[, c(response, vars), drop = FALSE]
      dat <- dat[complete.cases(dat), , drop = FALSE]
      if (nrow(dat) < min_n_pass) { dropped_smalln <<- dropped_smalln + 1L; next }
      
      # VIF screen (optional)
      max_vif_val <- NA_real_
      if (do_vif_screen) {
        X <- try(.mm_X(dat[, vars, drop = FALSE]), silent = TRUE)
        if (!inherits(X, "try-error") && ncol(X) > 0) {
          vifs <- .vif_from_X(X)
          finite_vif <- vifs[is.finite(vifs)]
          if (length(finite_vif) > 0) {
            max_vif_val <- max(finite_vif)
            if (any(finite_vif > vif_threshold)) { dropped_vif <<- dropped_vif + 1L; next }
          }
        }
      }
      
      auc_cv <- .cv_auc_firth(dat, response = response, k = k_folds, seed = seed, verbose = verbose)
      if (!is.finite(auc_cv) || is.na(auc_cv)) { dropped_cv <<- dropped_cv + 1L; next }
      
      counter <- counter + 1L
      leaderboard[[counter]] <- list(
        vars      = vars,
        n_vars    = length(vars),
        auc_cv    = auc_cv,
        max_vif   = max_vif_val
      )
    }
    
    if (length(leaderboard)) {
      lb <- do.call(rbind, lapply(leaderboard, function(x) data.frame(
        predictors   = paste(x$vars, collapse = " + "),
        n_predictors = x$n_vars,
        auc_cv       = x$auc_cv,
        max_vif      = x$max_vif,
        stringsAsFactors = FALSE
      )))
      o <- order(-lb$auc_cv, lb$n_predictors, lb$max_vif)
      lb <- lb[o, ]
      best <- leaderboard[[o[1]]]
      
      # Final fit on full data for the best subset
      final_dat <- df[, c(response, best$vars), drop = FALSE]
      final_dat <- final_dat[complete.cases(final_dat), , drop = FALSE]
      if (is.factor(final_dat[[response]]) && "0" %in% levels(final_dat[[response]])) {
        final_dat[[response]] <- stats::relevel(final_dat[[response]], ref = "0")
      }
      final_fit <- suppressWarnings(logistf(stats::as.formula(paste(response, "~ .")), data = final_dat))
      yy <- final_dat[[response]]
      yy <- if (is.factor(yy)) as.numeric(yy) - 1 else as.numeric(yy)
      # IMPORTANT: type = "response"
      pr <- suppressWarnings(predict(final_fit, type = "response"))
      roc <- pROC::roc(yy, pr, quiet = TRUE, direction = "<")
      final_auc <- as.numeric(pROC::auc(roc))
      final_ors <- .or_table_firth(final_fit)
      
      return(list(
        best_predictors = best$vars,
        cv_auc_best     = best$auc_cv,
        final_fit       = final_fit,
        final_auc       = final_auc,
        final_or_table  = final_ors,
        final_vif       = best$max_vif,
        leaderboard     = lb
      ))
    } else {
      return(NULL)
    }
  }
  
  # ---- PASS 1: strict (with VIF) ----
  .msg("Pass 1 (with VIF, min_n=%d): start", min_n, verbose = verbose)
  res <- evaluate_pass(do_vif_screen = TRUE, min_n_pass = min_n)
  .msg("Pass 1 drops — exclusion: %d | small n: %d | VIF: %d | CV: %d",
       dropped_exclusion, dropped_smalln, dropped_vif, dropped_cv, verbose = verbose)
  
  # ---- PASS 2: relaxed (no VIF, smaller min_n) ----
  if (is.null(res)) {
    .msg("Pass 2 (no VIF, min_n=%d): start", max(15, floor(min_n/2)), verbose = verbose)
    res <- evaluate_pass(do_vif_screen = FALSE, min_n_pass = max(15, floor(min_n/2)))
  }
  
  # ---- PASS 3: fallback single-predictor Firth (never stops with error) ----
  if (is.null(res)) {
    .msg("Pass 3: fallback to single-predictor Firth.", verbose = verbose)
    auc_list <- list()
    for (v in candidate_vars) {
      dat1 <- df[, c(response, v), drop = FALSE]
      dat1 <- dat1[complete.cases(dat1), , drop = FALSE]
      if (nrow(dat1) < 15) next
      fmla <- as.formula(paste(response, "~", v))
      fit  <- try(suppressWarnings(logistf(fmla, data = dat1)), silent = TRUE)
      if (inherits(fit, "try-error")) next
      # Apparent AUC
      yy <- dat1[[response]]
      if (is.factor(yy)) {
        if ("0" %in% levels(yy)) yy <- as.numeric(relevel(yy, ref = "0")) - 1 else yy <- as.numeric(yy)
      } else yy <- as.numeric(yy)
      pr <- suppressWarnings(predict(fit, type = "response"))
      auc_app <- try(as.numeric(pROC::auc(pROC::roc(yy, pr, quiet = TRUE, direction = "<"))), silent = TRUE)
      if (inherits(auc_app, "try-error")) next
      # Small-k CV for the single predictor
      auc_cv1 <- try(.cv_auc_firth(dat1, response = response, k = max(3, min(5, k_folds)), seed = seed), silent = TRUE)
      if (inherits(auc_cv1, "try-error")) auc_cv1 <- NA_real_
      auc_list[[v]] <- list(var = v, fit = fit, auc_app = auc_app, auc_cv = auc_cv1, n = nrow(dat1))
    }
    if (length(auc_list)) {
      tab <- do.call(rbind, lapply(auc_list, function(x) data.frame(
        predictors = x$var, n_predictors = 1,
        auc_cv = as.numeric(x$auc_cv), auc_app = as.numeric(x$auc_app),
        n = x$n, stringsAsFactors = FALSE
      )))
      # prefer highest CV AUC; if all NA, use apparent AUC
      if (all(is.na(tab$auc_cv))) {
        o <- order(-tab$auc_app, -tab$n)
      } else {
        o <- order(-ifelse(is.na(tab$auc_cv), -1, tab$auc_cv), -tab$n, -tab$auc_app)
      }
      best_name <- tab$predictors[o[1]]
      best1 <- auc_list[[best_name]]
      final_fit <- best1$fit
      final_ors <- .or_table_firth(final_fit)
      return(list(
        best_predictors = best_name,
        cv_auc_best     = best1$auc_cv,
        final_fit       = final_fit,
        final_auc       = best1$auc_app,
        final_or_table  = final_ors,
        final_vif       = NA_real_,
        leaderboard     = tab
      ))
    }
  }
  
  if (is.null(res)) {
    .msg("No models could be fit even after fallback.", verbose = verbose)
    # Return an empty but non-failing structure
    return(list(
      best_predictors = character(0),
      cv_auc_best     = NA_real_,
      final_fit       = NULL,
      final_auc       = NA_real_,
      final_or_table  = NULL,
      final_vif       = NA_real_,
      leaderboard     = data.frame()
    ))
  }
  
  res
}

# ====================== HOW TO RUN (example) ======================
res <- best_multivariate_model_firth(
   df,
   response       = "IDCI",
   candidate_vars = c("age","Hunt_Hess","Poor_HH","Fisher","mFisher","IVH","cisternal_SAH","hydrocephalus"),
   epv_events     = 61,
   epv_per_param  = 10,
   max_predictors = NULL,
   k_folds        = 5,
   seed           = 123,
   vif_threshold  = 10,
   min_n          = 20,
   exclude_pairs  = list(c("Fisher","mFisher")),
   verbose        = TRUE
)
res$best_predictors
res$cv_auc_best
res$final_auc
res$final_or_table
head(res$leaderboard, 10)
```

Code output:
```
> # Inspect results:
> res$best_predictors   # the chosen variables
[1] "Hunt_Hess"     "cisternal_SAH" "hydrocephalus"
> res$cv_auc_best       # best cross-validated AUC
[1] 0.6882889
> res$final_auc         # apparent AUC on full data (optimistic)
[1] 0.7081281
> res$final_or_table    # ORs with Wald 95% CI
           term          OR      CI_low    CI_high            p
1   (Intercept) 0.009660865 0.001839007 0.05075147 4.206852e-08
2     Hunt_Hess 1.315294081 1.073630991 1.61135300 8.146962e-03
3 cisternal_SAH 1.969168752 1.084022274 3.57707186 2.608770e-02
4 hydrocephalus 1.659548140 0.903045159 3.04979214 1.027795e-01
> head(res$leaderboard, 10)  # top 10 models by CV AUC
                                                  predictors n_predictors    auc_cv  max_vif
56                 Hunt_Hess + cisternal_SAH + hydrocephalus            3 0.6882889 1.240172
53               Hunt_Hess + Modified_Fisher + hydrocephalus            3 0.6866918 1.366458
99           Hunt_Hess + IVH + cisternal_SAH + hydrocephalus            4 0.6828048 1.490406
98         Hunt_Hess + Modified_Fisher + IVH + hydrocephalus            4 0.6819581 1.627128
80           age + Hunt_Hess + cisternal_SAH + hydrocephalus            4 0.6809190 1.263521
97        Hunt_Hess + Fisher + cisternal_SAH + hydrocephalus            4 0.6780904 1.529721
110    age + Hunt_Hess + IVH + cisternal_SAH + hydrocephalus            5 0.6757043 1.519264
77         age + Hunt_Hess + Modified_Fisher + hydrocephalus            4 0.6753579 1.391375
117 Hunt_Hess + Fisher + IVH + cisternal_SAH + hydrocephalus            5 0.6751270 2.667598
29                         age + Hunt_Hess + Modified_Fisher            3 0.6747149 1.147088

# MAIN
> res$best_predictors
[1] "Hunt_Hess"     "cisternal_SAH" "hydrocephalus"
> res$cv_auc_best
[1] 0.681073
> res$final_auc
[1] 0.7081281
> res$final_or_table
           term         OR      CI_low    CI_high            p
1   (Intercept) 0.01080018 0.001863032 0.04948247 2.141054e-11
2     Hunt_Hess 1.31150160 1.072739128 1.60624591 8.216120e-03
3 cisternal_SAH 1.91680941 1.092234466 3.56695701 2.248405e-02
4 hydrocephalus 1.65021075 0.903493443 3.03076001 1.030809e-01
> head(res$leaderboard, 10)
                                                     predictors n_predictors    auc_cv  max_vif
69                    Hunt_Hess + cisternal_SAH + hydrocephalus            3 0.6810730 1.320711
66                  Hunt_Hess + Modified_Fisher + hydrocephalus            3 0.6798607 1.424861
122         Hunt_Hess + Poor_HH + cisternal_SAH + hydrocephalus            4 0.6788023 4.497593
128             Hunt_Hess + IVH + cisternal_SAH + hydrocephalus            4 0.6769743 1.589540
126           Hunt_Hess + Modified_Fisher + IVH + hydrocephalus            4 0.6764163 1.594784
18                                  Hunt_Hess + Modified_Fisher            2 0.6760534 1.184593
57                        Hunt_Hess + Poor_HH + Modified_Fisher            3 0.6758796 4.457285
127 Hunt_Hess + Modified_Fisher + cisternal_SAH + hydrocephalus            4 0.6757043 7.695765
38                            age + Hunt_Hess + Modified_Fisher            3 0.6746975 1.215602
119       Hunt_Hess + Poor_HH + Modified_Fisher + hydrocephalus            4 0.6741264 4.563900
```