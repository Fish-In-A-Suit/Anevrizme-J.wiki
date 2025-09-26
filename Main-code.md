```r
df <- read.csv("data2.csv")

extract_or_summary_single <- function(model, var) {
  coefs <- coef(model)
  terms <- setdiff(names(coefs), "(Intercept)")
  terms <- terms[ terms == var | startsWith(terms, paste0(var)) ]
  if (!length(terms)) return(NULL)
  
  one <- function(tn) {
    or <- exp(unname(coefs[tn]))
    ci_obj <- try(suppressMessages(confint(model, parm = tn)), silent = TRUE)
    if (inherits(ci_obj, "try-error")) ci_obj <- suppressWarnings(confint.default(model, parm = tn))
    ci_vec <- if (is.matrix(ci_obj)) ci_obj[1, , drop = TRUE] else ci_obj
    ci_vec <- exp(as.numeric(ci_vec))
    p  <- tryCatch(summary(model)$coefficients[tn, "Pr(>|z|)"], error = function(e) NA_real_)
    
    # Extract level: only meaningful if tn != var
    level <- if (tn == var) NA_character_ else sub(paste0("^", var), "", tn)
    
    data.frame(
      Variable = var,
      Level    = level,
      OR       = round(or, 3),
      CI_lower = round(ci_vec[1], 3),
      CI_upper = round(ci_vec[2], 3),
      p_value  = signif(p, 3),
      N        = nobs(model),
      row.names = NULL
    )
  }
  
  do.call(rbind, lapply(terms, one))
}

extract_or_summary <- function(model, vars) {
  do.call(rbind, lapply(vars, function(v) extract_or_summary_single(model, v)))
}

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

# Model 1: Cisternal SAH (ordinal 1-3)... 1 = no sah, 2 = thin sah, 3 = thick sah
model1 <- glm(IDCI ~ cisternal_SAH, data = df, family = binomial)
# Vpliv cisternal_SAH na IDCI lahko obravnavamo kot ordinalno spremenljivko ali kot faktor
#
# If you believe there is a monotonic, linear increase in risk of IDCI with increasing SAH thickness 
# (i.e., thick SAH is worse than thin SAH, which is worse than no SAH) -> use ordinal numeric (don't convert to factor)
# It gives you: A single OR per unit increase in SAH severity.
# 
# If you're unsure of linearity or want to independently assess the risk of thin SAH and thick SAH (e.g., thick SAH might 
# increase odds but thin SAH might not) or you want to compare each category to baseline, then -> use as categorical factor (convert to factor)
# It gives: Separate ORs for thin vs no SAH, and thick vs no SAH. No assumption of linear trend.
# 
# What’s common in practice?
# Exploratory medical studies often go with factors to avoid assuming linearity. There MUST BE >= 10 events per predictor level.
# Hypothesis-driven studies with ordinal predictors and small sample sizes often use ordinal for statistical efficiency. Also use if your sample size is small or you want parsimonious modeling.
#
# If you're not converting to factor, then you're treating cisternal_SAH as a  numeric ordinal variable. The model assumes a linear relationship between the predictor and the log-odds of the outcome.
# The odds ratio is the same per unit increase, i.e., multiplicative effect per SAH step.

# Check if linear regression modelling is better, or if you need to use factors - compare the models
# If the p-value is NOT significant (e.g., > 0.05): No evidence that the linearity assumption is wrong. Numeric ordinal model is OK.
# If the p-value IS significant: Factor model fits better → the relationship between cisternal_SAH and IDCI is not linear in log-odds.
model_ordinal <- glm(IDCI ~ cisternal_SAH, data = df, family = binomial)
model_categorical <- glm(IDCI ~ cisternal_SAH_cat, data = df, family = binomial)
lrt <- anova(model_ordinal, model_categorical, test = "Chisq")  # Likelihood ratio test
p_val <- lrt$`Pr(>Chi)`[2]
AIC(model_ordinal, model_categorical)                   # Lower AIC is better
cat(if (is.na(p_val)) "Could not extract a valid p-value.\n" else 
  if (p_val > 0.05) paste0("p = ", round(p_val, 4), " → Not significant. Ordinal model is appropriate.\n") else 
    paste0("p = ", round(p_val, 4), " → Significant. Use categorical model.\n"))
# Result: p = 0.185 -> No evidence that the factor model fits significantly better.
# Ordinal model AIC = 384.93, Categorical model AIC = 385.18; The ordinal model has slightly lower AIC, suggesting better parsimony.
# The assumption of linearity in log-odds is reasonable. You can now report a single odds ratio per unit increase in SAH severity.
extract_or_summary(model_ordinal, "cisternal_SAH")
# OR = 2.724, CI = [1.598 - 4.986], p = 0.000513 <- THIS IS FOR ORDINAL, NOT FACTORS !

# Chi2 and Fisher exact test on effect of cisternal SAH on IDCI
# Why even these two tests, if we already have logistic regression?
# Either as a fast screening tool for association, or for confirming regression results.
# They only check for "Are IDCI and cisternal_SAH statistically dependent?"
# They do not estimate ORs, adjust for covariances (like hydrocephalus) and they don't allow modelling trend. 
table <- table(df$IDCI, df$cisternal_SAH)
# chisq.test(table) # Requires all expected cell counts >=5 -> since there is a 0 in the cell, you need to report Fisher !!
fisher.test(table)
# fisher: p-value = 0.0009538
# IDCI No_SAH Thin_SAH Thick_SAH
# 0     26      161       239
# 1      0       15        53


# Model 2: Intraventricular hemorrhage (IVH); IVH: 0 = no, 1 = yes
# In a medical journal context, when modeling a binary variable like IVH (0 = No, 1 = Yes) in logistic regression, 
# the standard and most appropriate approach is to model as a numeric variable (not as a factor). It is mathematically equivalent to using 
# a factor with two levels — logistic regression automatically interprets 0/1 as reference and effect. Interpretation remains clear:
# The coefficient (β₁) gives the log-odds difference between IVH = 1 vs IVH = 0. Exponentiating it (exp(β₁)) yields the odds ratio for having IVH.
model_IVH_ord <- glm(IDCI ~ IVH, data = df, family = binomial)
extract_or_summary(model_IVH_ord, "IVH")
# OR = 1.853, CI = [1.09 - 3.123], p = 0.0212

# Model 3: Intraparenchymal hemorrhage (HIC)
model_HIC_ord <- glm(IDCI ~ HIC, data = df, family = binomial)
extract_or_summary(model_HIC_ord, "HIC")
# OR = 1.666, CI = [0.941 - 2.881], p = 0.0723

# ADJUST FOR HYDROCEPHALUS
# Model 1: Cisternal SAH (ordinal 1-3), adjusted for hydrocephalus
model1 <- glm(IDCI ~ cisternal_SAH + hydrocephalus, data = df, family = binomial)
extract_or_summary(model1, c("cisternal_SAH", "hydrocephalus"))
# cisternal_SAH: OR = 2.120, CI = [1.212 - 1.356], p = 0.0121
# hydrocephalus: OR = 2.353, CI = [1.212 - 1.356], p = 0.00249

# Model 2: Intraventricular hemorrhage (IVH), adjusted for hydrocephalus
model2 <- glm(IDCI ~ IVH + hydrocephalus, data = df, family = binomial)
extract_or_summary(model2, c("IVH", "hydrocephalus"))
# IVH: OR = 1.165, CI = [0.612 - 1.423], p = 0.640
# hydrocephalus: OR = 2.664, CI = [0.612 - 1.423], p = 0.0022

# Model 3: Intraparenchymal hemorrhage (HIC), adjusted for hydrocephalus
model3 <- glm(IDCI ~ HIC + hydrocephalus, data = df, family = binomial)
extract_or_summary(model3, c("HIC", "hydrocephalus"))
# HIC: OR = 1.379, CI = [0.745 - 1.581], p = 0.293
# hydrocephalus: OR = 2.724, CI = [0.745 - 1.581], p = 0.000335

# Discussion:
# Why is IVH significant in the unadjusted model, and insignificant when adjusting for hydrocephalus?
# The reason IVH is no longer statistically significant after adjusting for hydrocephalus is because of confounding and overlapping explanatory power between these two variables.
# IVH and hydrocephalus are strongly biologically linked: Blood in the ventricles (IVH) can obstruct CSF flow, leading to acute hydrocephalus.
# So, IVH might increase risk of IDCI only indirectly, by causing hydrocephalus, which in turn contributes to cerebral ischemia.
# This means: In the unadjusted model, IVH captures both its own effect and the effect of hydrocephalus.
# In the adjusted model, the effect of hydrocephalus is separated out, and what remains attributable solely to IVH is no longer significant.
# Thus -> Hydrocephalus is a stronger and more proximal predictor. The OR for hydrocephalus remains high and significant in all adjusted models.
# This suggests that hydrocephalus, not IVH per se, is the direct driver of IDCI risk in your cohort.

# ADJUST FOR HUNT-HESS
model1 <- glm(IDCI ~ cisternal_SAH + Hunt_Hess, data = df, family = binomial)
extract_or_summary(model1, c("cisternal_SAH", "Hunt_Hess"))
model2 <- glm(IDCI ~ IVH + Hunt_Hess, data = df, family = binomial)
extract_or_summary(model2, c("IVH", "Hunt_Hess"))
model3 <- glm(IDCI ~ HIC + Hunt_Hess, data = df, family = binomial)
extract_or_summary(model3, c("HIC", "Hunt_Hess"))

# ADJUST FOR AGE
model1 <- glm(IDCI ~ cisternal_SAH + age, data = df, family = binomial)
extract_or_summary(model1, c("cisternal_SAH", "age"))
model2 <- glm(IDCI ~ IVH + age, data = df, family = binomial)
extract_or_summary(model2, c("IVH", "age"))
model3 <- glm(IDCI ~ HIC + age, data = df, family = binomial)
extract_or_summary(model3, c("HIC", "age"))

# Adjust for AGE + HUNT_HESS + HYDROCEPHALUS HERE
model1 <- glm(IDCI ~ cisternal_SAH + age + Hunt_Hess + hydrocephalus, data = df, family = binomial)
extract_or_summary(model1, c("cisternal_SAH", "age", "Hunt_Hess", "hydrocephalus"))
model2 <- glm(IDCI ~ IVH + age + Hunt_Hess + hydrocephalus, data = df, family = binomial)
extract_or_summary(model2, c("IVH", "age", "Hunt_Hess", "hydrocephalus"))
model3 <- glm(IDCI ~ HIC + age + Hunt_Hess + hydrocephalus, data = df, family = binomial)
extract_or_summary(model3, c("HIC", "age", "Hunt_Hess", "hydrocephalus"))


# FULL UNIVARAITE ANALYSIS
# 12.09.2025 sestanek: Na podlagi HIC analize naredimo cutoff še pri 3,8ml in binarno pogledamo -> HIC38ml

# in df add a new vaiable HIC38ml, it is a binary 0 = no, 1 = yes, where 0 means patient has less than 3.8 ml HIC, and 1 means patient has more than or equal to 3.8 ml HIC
df$HIC38ml_fac <- with(df, ifelse(HIC == 1, ifelse(volume >= 3.8, 1L, 0L), NA_integer_))

predictors <- c("sex_cat", "age", "treatment_modality_cat", "Hunt_Hess", "Poor_HH",
                "Fisher", "Modified_Fisher", "IVH", "cisternal_SAH", "HIC", "HIC38ml_fac",
                "CVI", "subtype_location", "volume",
                "midline_shift", "hydrocephalus")
setdiff(predictors, names(df))
str(df[, predictors])

# debugging
bad <- list()
ok  <- list()
for (var in predictors) {
  model <- glm(reformulate(var, response = "IDCI"), data = df, family = binomial)
  res <- try(extract_or_summary(model, var), silent = TRUE)
  if (inherits(res, "try-error")) {
    bad[[var]] <- list(error=res, model=model)
    message("❌ Failed: ", var)
  } else {
    ok[[var]] <- res
    message("✅ OK: ", var)
  }
}

show_problem <- function(var, model) {
  message("\n--- Diagnostics for: ", var, " ---")
  
  # 2a) How many complete cases?
  cc <- complete.cases(df[, c("IDCI", var)])
  message("Complete cases used: ", sum(cc))
  
  # 2b) Coefficients actually in the model
  cn <- names(coef(model))
  message("Coefficient names: ", paste(cn, collapse=", "))
  
  # Does the model have any term beyond the intercept?
  if (length(setdiff(cn, "(Intercept)")) == 0L) {
    message("• No estimable coefficient beyond intercept (single level or no variance).")
  }
  
  # 2c) Does your requested term exist?
  wanted <- var
  present <- wanted %in% cn || any(startsWith(setdiff(cn, "(Intercept)"), paste0(var)))
  message("Requested term found in coefficients? ", present)
  
  # 2d) Levels / variance after NA drop
  if (is.factor(df[[var]])) {
    levs <- levels(droplevels(df[[var]][cc]))
    message("Levels after NA drop: ", paste(levs, collapse=", "))
    if (length(levs) < 2) message("• Factor has <2 levels among complete cases.")
    # Cross-tab with outcome to spot separation
    print(table(IDCI=df$IDCI[cc], X=droplevels(df[[var]][cc])))
  } else {
    v <- var(df[[var]][cc], na.rm = TRUE)
    message("Variance (numeric) among complete cases: ", v)
    if (!is.finite(v) || v == 0) message("• No variance in numeric predictor.")
  }
  
  # 2e) Try confint to see the precise failure
  # Pick the first non-intercept coefficient if any
  term_names <- setdiff(cn, "(Intercept)")
  if (length(term_names)) {
    tn <- term_names[1]
    message("Trying confint() on term: ", tn)
    print(try(suppressMessages(confint(model, parm = tn)), silent = TRUE))
  }
}

# Run diagnostics for each failed var
lapply(names(bad), function(v) show_problem(v, bad[[v]]$model))

# Store all univariate results
univariate_results <- do.call(rbind, lapply(predictors, function(var) {
  model <- glm(as.formula(paste("IDCI ~", var)), data = df, family = binomial)
  extract_or_summary(model, var)
}))
print(format(univariate_results, scientific = FALSE, digits = 4), row.names = FALSE)


# Evaluation of Hunt-Hess effect on IDCI numeric vs as a factor.
# Best practice to model it as ordinal numeric. However, you can also model it as a factor, if: You don’t want to assume linearity (e.g., maybe HH 3 is much worse than 2, but 4 isn’t worse than 3).
model_HH_ord <- glm(IDCI ~ Hunt_Hess, data = df, family = binomial)
extract_or_summary(model_HH_ord)
model_HH_cat <- glm(IDCI ~ Hunt_Hess_cat, data = df, family = binomial)
extract_or_summary_cat(model_HH_cat)
lrt <- anova(model_HH_ord, model_HH_cat, test = "Chisq")  # Likelihood ratio test
p_val <- lrt$`Pr(>Chi)`[2]
AIC(model_HH_ord, model_HH_cat)                   # Lower AIC is better
# p = 0.2023547 -> Numeric Hunt-Hess model is okay. 
# Categorical model:
#                Estimate Std. Error z value Pr(>|z|)    
# (Intercept)     -2.5455     0.2998  -8.491  < 2e-16 ***
# Hunt_Hess_cat2   0.1032     0.4456   0.232  0.81688    
# Hunt_Hess_cat3   1.1437     0.4096   2.792  0.00523 ** 
# Hunt_Hess_cat4   1.4777     0.4605   3.209  0.00133 ** 
# Hunt_Hess_cat5   1.2273     0.3957   3.102  0.00193 ** 
# 
# Interpretation: Hunt–Hess grades 3, 4, and 5 are all significantly associated with increased odds of IDCI compared to grade 1.
# Grade 2 is not significantly different from grade 1, suggesting that mild clinical deterioration (1 → 2) does not meaningfully increase IDCI risk.
# Grades 3–5 show a substantial and statistically significant increase in risk.

# Evaluation of Fisher effect on IDCI numeric vs as a factor.
model_Fisher_ord <- glm(IDCI ~ Fisher, data = df, family = binomial)
extract_or_summary(model_Fisher_ord)
# OR = 1.924, 95% CI = [1.387, 2.748], p = 0.000165 -> Each 1-point increase in Fisher grade is associated with 1.92× higher odds of IDCI.
model_Fisher_cat <- glm(IDCI ~ Fisher_cat, data = df, family = binomial)
extract_or_summary_cat(model_Fisher_cat)
lrt <- anova(model_Fisher_ord, model_Fisher_cat, test = "Chisq")
p_val <- lrt$`Pr(>Chi)`[2]
p_val
AIC(model_Fisher_ord, model_Fisher_cat)  
# No evidence that the factor model fits better than the ordinal one. -> use ordinal model
# Estimate Std.Error z.value Pr...z..      OR Sig
# (Intercept) -17.5661  824.9206  -0.021   0.9830       0    
# Fisher_cat2  14.6304  824.9207   0.018   0.9858 2259017    
# Fisher_cat3  15.9021  824.9207   0.019   0.9846 8057730    
# Fisher_cat4  16.1144  824.9207   0.020   0.9844 9963027    
# -> None of the Fisher_cat levels are statistically significant. 
# Extremely wide SEs and near-zero z-values suggest quasi-complete separation or data sparsity in some levels.
# The model is unstable — the extremely high odds ratios are not meaningful here. -> there is data separation issue.
table(df$Fisher_cat, df$IDCI)
prop.table(table(df$Fisher_cat, df$IDCI), margin = 1)
# tables show data separation
library(logistf)
model_firth <- logistf(IDCI ~ Fisher_cat, data = df)
summary(model_firth)
# Firth corrects the data separation issue
#              coef      se(coef)  lower 0.95 upper 0.95  Chisq    p                 method
# (Intercept) -3.8501476 1.429179 -8.6941275  -1.878953 28.4103534 9.813906e-08      2
# Fisher_cat2  0.9901469 1.484995 -1.2027602   5.873526  0.5826573 0.4452726         2
# Fisher_cat3  2.2022434 1.445446  0.1686014   7.057759  4.7586003 0.02915225        2
# Fisher_cat4  2.4087339 1.440669  0.3935358   7.260864  6.2692566 0.01228507        2
# 
# Interpretation: 
# Fisher grades 3 and 4 are significantly associated with higher IDCI risk compared to grade 1.
# Fisher grade 2 is not statistically significant.
# Model fit is good: LRT p = 0.00045; Wald test p = 0.


# --- MULTIVARIATE ANALYSIS ---
# Pitfalls of MVM:
#   - overfitting: including too many predictors relative to the number of outcome events. The model fits the training data too closely and performs poorly on new data.
#   - multicollinearity: strong correlation between predictors (e.g., Fisher vs Modified Fisher vs cisternal_SAH), leading to unstable coefficient estimates.
#   - sparse data bias: categories with few events can cause quasi-complete separation, inflating standard errors (you observed this in your Fisher_cat model).
#   - inappropriate modeling of ordinal variables: Treating ordinal variables as continuous without checking linearity in log-odds (you correctly checked this).
#   - unvalidated model: Failure to internally validate leads to inflated performance estimates (especially AUC).
# 
# The number of variables to include depends on the number of outcome events - rule of thumb:
# (events per variable, EPV): minimum 10 events per variable (Peduzzi et al, 1996), modern approach with penalized methods 
# (like Firth or LASSO): 5-9 EPV acceptable (only with internal validation)
# Example: 512 patients, IDCI incidence = 66 events -> safely include 6-7 variables, possibly 9-10 with penalization and boostrapping
#
# You can construct multiple multivariate models, eg:
#  - clinical model: use clinical predictors, e.g. Hunt-Hess, age, hydrocephalus
#  - imaging model: cisternal SAH, HIC, IVH (shows imaging's standalone predictive power)
#  - combined model: clinical + imaging predictors
# You can then compare AUC (discrimination), Hosmer-Lemeshow (calibration), AIC/BIC (parsimony) and Brier score (overall accuracy)
#
# What to do?
#   1. Start with 6-7 predictors
#   2. Check EPV: ensure >=10 events per predictor variable, or use Firth/logistf
#   3. Validate model: Use 10-fold CV or boostrap
#   4. Compare different multivariate models
#   5. Consider parsimony: use AIC or LASSO to remove weak predictors if sample size is limited

# mvm_1 (mixed, based on significance): age, Hunt-Hess, IVH, cisternal_SAH, HIC, hydrocephalus
mvm_1 <- glm(IDCI ~ age + Hunt_Hess + IVH + cisternal_SAH + HIC + hydrocephalus, data = df, family = binomial)
summary(mvm_1)
# check multicollinearity
library(car)
vif(mvm_1) # # VIF > 5–10 indicates multicollinearity; drop or combine variables with high VIFs

# Statistically significant independend predictors: Hunt_Hess, cisternal_SAH
#                Estimate Std. Error z value Pr(>|z|)    
#(Intercept)   -5.089364   0.994103  -5.120 3.06e-07 ***
# age            0.009244   0.010513   0.879   0.3792    
# Hunt_Hess      0.261165   0.113523   2.301   0.0214 *  
# IVH           -0.052923   0.353862  -0.150   0.8811    
# cisternal_SAH  0.662595   0.306653   2.161   0.0307 *  
# HIC            0.073380   0.339727   0.216   0.8290    
# hydrocephalus  0.494387   0.346786   1.426   0.1540    
#
# But if I remove Hunt_Hess from mvm_1, then cisternal_SAH and hydrocephalus becomes significant:
#                Estimate Std. Error z value Pr(>|z|)    
#(Intercept)   -4.89161    0.97323  -5.026    5e-07 ***
# age            0.01093    0.01033   1.058   0.2899    
# IVH            0.07966    0.34735   0.229   0.8186    
# cisternal_SAH  0.74658    0.30149   2.476   0.0133 *  
# HIC            0.32702    0.32217   1.015   0.3101    
# hydrocephalus  0.71741    0.33160   2.163   0.0305 *   
# 
# VIF results for multicollinearity: age 1.05, HH 1.46, IVH 1.54, cisternal_SAH 1.06, HIC 1.25, hydrocephalus 1.54
# -> no variables are multicollinear
#
# The issue why exclusion of HH makes hydrocephalus significant is not multicollinearity, but CONFOUNDING:
#   - multicollinearity: High correlation between two or more predictors, causing unstable estimates
#   - confounding (="shared explanatory power"): One variable masks or distorts the effect of another on the outcome
# Thus: Hunt_Hess is a confounder of the relationship between hydrocephalus and IDCI.
# Patients with more severe neurological status (higher Hunt-Hess) are more likely to have hydrocephalus
# Hunt-Hess “captures” part of the predictive value that would otherwise be attributed to hydrocephalus
# So hydrocephalus appears non-significant (its unique contribution is reduced)
#
# What to do?
#   - keep both
#   - drop Hunt-Hess
#   - drop hydrocephalus
#   - use a causal diagram
summary(glm(IDCI ~ hydrocephalus, data = df, family = binomial))  # crude effect
summary(glm(IDCI ~ hydrocephalus + Hunt_Hess, data = df, family = binomial))  # adjusted
# only hydrocephalus:
# hydrocephalus   1.0952     0.2741   3.996 6.43e-05 ***
# AIC: 365.92
# hydrocephalus and hunt-hess:
# hydrocephalus   0.6657     0.3093   2.153  0.03136 *  
# Hunt_Hess       0.3024     0.1023   2.956  0.00312 ** 
# AIC: 358.63
#
# Hydrocephalus remains significant, but its effect size is attenuated: OR drops from 2.99 to 1.95 after adjustment.
# Hunt-Hess is independently and significantly associated with IDCI (OR = 1.35 per unit increase).
# AIC drops from 365.92 → 358.63, indicating better model fit with both predictors included.
# 
# -> keep both hydrocephalus and hunt-hess, as including both improved predictive performance (lower AIC)
#
# Determine which combination of predictors creates the best MVM
#   - STEP1: Use AIC-based stepwise selection
#   - STEP2: Use LASSO -> utomatically performs shrinkage and variable selection, especially useful with collinearity or limited EPV.

# Stepwise selection:
step_model <- step(mvm_1, direction = "both")
summary(step_model)
# Stepwise AIC iteratively removed: IVH, HIC and age, as dropping each of them reduced AIC
# The final selected model is: IDCI ~ Hunt_Hess + cisternal_SAH + hydrocephalus

# LASSO: 
library(glmnet)
df_model <- df[, c("IDCI", "age", "Hunt_Hess", "IVH", "cisternal_SAH", "HIC", "hydrocephalus")]
df_model <- na.omit(df_model)  # drop missing
x <- model.matrix(IDCI ~ . - 1, data = df_model)  # predictors
y <- df_model$IDCI
# run cross-validate lasso:
cv_lasso <- cv.glmnet(x, y, alpha = 1, family = "binomial")
plot(cv_lasso)
coef(cv_lasso, s = "lambda.min")
#
# Retained variables: age, Hunt_Hess, cisternal_SAH, hydrocephalus (dropped: IVH, HIC)
# LASSO also included age (not included in stepwise selection)
# Why? Stepwise selection minimizes AIC, while LASSO minimizes cross-validated deviance. 
# LASSO can keep weak predictors (like age) if they add marginal predictive value without overfitting
# Which model to use then?
#   interpretabiity -> stepwise AIC; cleaner, clinically intuitive
#   robust prediction -> LASSO: better generalizability, avoids overfitting

# Running both models (step, LASSO) on the same validation metrics:
library(pROC)
pred_step <- predict(step_model, type = "response")
pred_lasso <- predict(cv_lasso, newx = x, s = "lambda.min", type = "response")
# compare AUC
roc_step <- roc(df_model$IDCI, pred_step)
roc_lasso <- roc(df_model$IDCI, as.vector(pred_lasso))
auc(roc_step)
auc(roc_lasso)
# step AUC: 0.7081, LASSO AUC: 0.71 -> LASSO is better -> keep age, Hunt_Hess, cisternal_SAH and hydrocephalus

# Now, construct a model with age, Hunt_Hess, cisternal_SAH and hydrocephalus
# and perform internal validation on the model.
mvm_2 <- glm(IDCI ~ age + Hunt_Hess + cisternal_SAH + hydrocephalus, 
             data = df_model, family = binomial)
summary(mvm_2)
# Cross-validation
library(caret)
# Convert to factor for caret
df_model$IDCI <- factor(ifelse(df_model$IDCI == 1, "Yes", "No"))
# Set up 10-fold CV
ctrl <- trainControl(method = "cv", number = 10, classProbs = TRUE, summaryFunction = twoClassSummary)
cv_model <- train(IDCI ~ age + Hunt_Hess + cisternal_SAH + hydrocephalus, 
                  data = df_model, method = "glm", family = "binomial", 
                  metric = "ROC", trControl = ctrl)
print(cv_model)
# TWO ERRORS HERE:
# (1): Warning message: glm.fit: algorithm did not converge, output: Estimate Std. Error z value Pr(>|z|) = all 0 or 1
#   All estimates are either near-zero or enormous, with huge standard errors
#   The model’s null deviance is 0, residual deviance is nearly zero → this is a classic sign of perfect separation
#   -> leads to overfitting
# Solutions:
#   a. Use Firth's penalized logistic regression
#   b. Drop variables that may cause separation: inspect cross-tabulations (e.g. table(df_model$IDCI, df_model$hydrocephalus)) -> if any cell has 0 observations -> drop
#
# Inspecting variables via tables:
table(df_model$IDCI, df_model$hydrocephalus)
table(df_model$IDCI, df_model$cisternal_SAH)
table(df_model$IDCI, df_model$age)
table(df_model$IDCI, df_model$Hunt_Hess)
# Cisternal SAH has 0 in one cell:
#       1   2   3
# No   24 156 226
# Yes   0  15  49
# The maximum likelihood estimate (MLE) cannot converge, because it would need to drive the coefficient for cisternal_SAH = 1 toward −∞, and others toward +∞.
#
# Solution: Firth's regression
#   - specifically designed to handle complete and quasi-complete separation
#   - avoids infinite estimates and huge standard errors
library(logistf)
model_firth <- logistf(IDCI ~ age + Hunt_Hess + cisternal_SAH + hydrocephalus, data = df_model)
summary(model_firth)
#                       coef   se(coef)  lower 0.95  upper 0.95      Chisq            p method
#(Intercept)   -4.947040125 0.96592521 -6.96717869 -3.12278672       32.6896026   1.081140e-08      2
#age            0.008910984 0.01028859 -0.01140755  0.02948079       0.7368311    0.3906779         2
#Hunt_Hess      0.262269621 0.10243822  0.05983062  0.46606912       6.4372081    0.01117542       2
#cisternal_SAH  0.634231551 0.29634249  0.07222654  1.25498952       4.9445833    0.02617255       2
#hydrocephalus  0.464351723 0.30803862 -0.14399263  1.07725485       2.2400589    0.1344759        2
# The model is valid and stable (no convergence issues).
#
# Unfortunately, Firth's penalized regression (logistf) is not natively supported by the caret or tidymodels ecosystem
# -> MANUAL K-FOLD CROSS VALIDATION
#      Split the data into k folds (e.g., 10)
#      For each fold: fit the Firth model on training data -> predict probability on the held-out test fold -> compute AUC for that fold
#      Aggregate AUCs across foflds 
library(logistf)
library(pROC)
library(dplyr)
set.seed(42)
k <- 10
df_model$IDCI_numeric <- ifelse(df_model$IDCI == "Yes", 1, 0)
folds <- createFolds(df_model$IDCI_numeric, k = k, list = TRUE)
auc_folds <- numeric(k)
sens_folds <- numeric(k)
spec_folds <- numeric(k)
for (i in 1:k) {
  test_idx <- folds[[i]]
  train_data <- df_model[-test_idx, ]
  test_data <- df_model[test_idx, ]
  
  # Fit Firth model
  fit <- logistf(IDCI_numeric ~ age + Hunt_Hess + cisternal_SAH + hydrocephalus, data = train_data)
  
  # Predict probabilities
  pred_probs <- predict(fit, newdata = test_data, type = "response")
  
  # Classify using threshold = 0.5
  pred_class <- ifelse(pred_probs > 0.5, 1, 0)
  true_class <- test_data$IDCI_numeric
  
  # AUC
  roc_obj <- roc(true_class, pred_probs, quiet = TRUE)
  auc_folds[i] <- auc(roc_obj)
  
  # Confusion matrix
  cm <- table(factor(pred_class, levels = c(0, 1)),
              factor(true_class, levels = c(0, 1)))
  TP <- cm[2, 2]
  TN <- cm[1, 1]
  FP <- cm[2, 1]
  FN <- cm[1, 2]
  
  sens_folds[i] <- ifelse((TP + FN) == 0, NA, TP / (TP + FN))  # Sensitivity
  spec_folds[i] <- ifelse((TN + FP) == 0, NA, TN / (TN + FP))  # Specificity
}
mean_auc <- mean(auc_folds)
ci_auc <- quantile(auc_folds, c(0.025, 0.975))
mean_sens <- mean(sens_folds, na.rm = TRUE)
mean_spec <- mean(spec_folds, na.rm = TRUE)

# Report
cat("10-fold CV (Firth model):\n",
    "AUC:", round(mean_auc, 3), "\n",
    "95% CI for AUC:", round(ci_auc[1], 3), "-", round(ci_auc[2], 3), "\n",
    "Mean Sensitivity:", round(mean_sens, 3), "\n",
    "Mean Specificity:", round(mean_spec, 3), "\n")
# 10-fold CV AUC (Firth model): 0.699 
# 95% CI: 0.519 - 0.923 
# sens 0.00, spec 1.00
# Low AUC precision (wide confidence interval):

# Fix: Consider stratified k-fold CV, where each fold keeps similar proportions of infarct cases.
library(caret)  # for stratified folds
df_model$IDCI_numeric <- ifelse(df_model$IDCI == "Yes", 1, 0)  # Ensure binary numeric outcome
folds <- createFolds(df_model$IDCI_numeric, k = k, list = TRUE)
auc_folds <- numeric(k)
sensitivity_folds <- numeric(k)
specificity_folds <- numeric(k)
for (i in 1:k) {
  test_idx <- folds[[i]]
  train_data <- df_model[-test_idx, ]
  test_data <- df_model[test_idx, ]
  
  # Fit Firth model
  fit <- logistf(IDCI_numeric ~ age + Hunt_Hess + cisternal_SAH + hydrocephalus, data = train_data)
  
  # Predict
  pred_probs <- predict(fit, newdata = test_data, type = "response")
  pred_class <- ifelse(pred_probs >= 0.5, 1, 0)
  
  # AUC
  roc_obj <- roc(test_data$IDCI_numeric, pred_probs, quiet = TRUE)
  auc_folds[i] <- auc(roc_obj)
  
  # Confusion matrix with safe extraction
  cm <- table(factor(pred_class, levels = 0:1),
              factor(test_data$IDCI_numeric, levels = 0:1))
  
  TP <- ifelse(!is.na(cm["1", "1"]), cm["1", "1"], 0)
  TN <- ifelse(!is.na(cm["0", "0"]), cm["0", "0"], 0)
  FP <- ifelse(!is.na(cm["1", "0"]), cm["1", "0"], 0)
  FN <- ifelse(!is.na(cm["0", "1"]), cm["0", "1"], 0)
  
  # Handle divide-by-zero safely
  sensitivity_folds[i] <- if ((TP + FN) > 0) TP / (TP + FN) else NA
  specificity_folds[i] <- if ((TN + FP) > 0) TN / (TN + FP) else NA
}

# Aggregate metrics
mean_auc <- mean(auc_folds)
ci_auc <- quantile(auc_folds, c(0.025, 0.975))
mean_sens <- mean(sensitivity_folds, na.rm = TRUE)
mean_spec <- mean(specificity_folds, na.rm = TRUE)

# Output
cat("Stratified 10-fold CV (Firth model):\n",
    "AUC:", round(mean_auc, 3), 
    "\n95% CI:", round(ci_auc[1], 3), "-", round(ci_auc[2], 3), "\n",
    "Sensitivity:", round(mean_sens, 3), "\n",
    "Specificity:", round(mean_spec, 3), "\n")
# Stratified 10-fold CV AUC (Firth model): 0.672 
# 95% CI: 0.522 - 0.798 
#
# Still wide CI -> repeat stratified cross-validation multiple times (e.g. 10x10 CV)
repeats <- 10
k <- 10
set.seed(42)
auc_all <- c()
for (r in 1:repeats) {
  folds <- createFolds(df_model$IDCI_numeric, k = k, list = TRUE)
  for (i in 1:k) {
    test_idx <- folds[[i]]
    train_data <- df_model[-test_idx, ]
    test_data <- df_model[test_idx, ]
    
    fit <- logistf(IDCI_numeric ~ age + Hunt_Hess + cisternal_SAH + hydrocephalus, data = train_data)
    pred_probs <- predict(fit, newdata = test_data, type = "response")
    roc_obj <- roc(test_data$IDCI_numeric, pred_probs, quiet = TRUE)
    auc_all <- c(auc_all, auc(roc_obj))
  }
}
mean_auc <- mean(auc_all)
ci_auc <- quantile(auc_all, c(0.025, 0.975))
cat("Repeated stratified 10-fold CV (Firth):\n",
    "Mean AUC:", round(mean_auc, 3), "\n",
    "95% CI:", round(ci_auc[1], 3), "-", round(ci_auc[2], 3), "\n")
#  Mean AUC: 0.692 
#  95% CI: 0.502 - 0.92 
#  Model is still unbalanced. 
#  You have 61 positive cases out of 470 (13%) → very imbalanced. In some folds, there are very few positives, which destabilizes AUC estimation.
#  In 10-fold CV, each test fold has only ~6 positive cases → ROC curve is sensitive to small variations.
#
# -> Bootstrapping often gives more stable estimates with small datasets:
library(boot)
# Define bootstrap function
auc_fn <- function(data, indices) {
  d <- data[indices, ]
  fit <- logistf(IDCI_numeric ~ age + Hunt_Hess + cisternal_SAH + hydrocephalus, data = d)
  preds <- predict(fit, newdata = d, type = "response")
  roc_obj <- roc(d$IDCI_numeric, preds, quiet = TRUE)
  return(auc(roc_obj))
}
set.seed(42)
boot_results <- boot(df_model, auc_fn, R = 1000)
mean_auc <- mean(boot_results$t)
ci_auc <- boot.ci(boot_results, type = "perc")
cat("Bootstrap validation (Firth model):\n",
    "Mean AUC:", round(mean_auc, 3), "\n",
    "95% CI:", round(ci_auc$percent[4], 3), "-", round(ci_auc$percent[5], 3), "\n")
#  Mean AUC: 0.719 
#  95% CI: 0.661 - 0.779

# calibration assessment (Hosmer-Lemeshow):
# H-L test evaluates how well predicted probabilities match observed outcomes across groups (usually deciles) of predicted risk.
# It divides the data into g groups (here g = 10), sorts them by predicted probability, and compares observed vs expected IDCI frequencies within each group.
library(ResourceSelection)
hoslem.test(as.numeric(df_model$IDCI) - 1, predict(mvm_2, type = "response"), g = 10)
# Result: X-squared = 7.621, df = 8, p-value = 0.4713
# The model fits the data well in terms of calibration.
# There is no statistically significant difference between the predicted probabilities and the observed outcomes across risk deciles.
# Report this result in your paper as:
"Hosmer–Lemeshow test indicated good calibration (χ² = 7.62, df = 8, p = 0.47).”
```

Main code with output:
```
> df <- read.csv("data2.csv")
> n <- nrow(df)
> cat("Num patients:",n,"\n")
Num patients: 512 
> extract_or_summary_single <- function(model, var) {
+   coefs <- coef(model)
+   terms <- setdiff(names(coefs), "(Intercept)")
+   terms <- terms[ terms == var | startsWith(terms, paste0(var)) ]
+   if (!length(terms)) return(NULL)
+   
+   one <- function(tn) {
+     or <- exp(unname(coefs[tn]))
+     ci_obj <- try(suppressMessages(confint(model, parm = tn)), silent = TRUE)
+     if (inherits(ci_obj, "try-error")) ci_obj <- suppressWarnings(confint.default(model, parm = tn))
+     ci_vec <- if (is.matrix(ci_obj)) ci_obj[1, , drop = TRUE] else ci_obj
+     ci_vec <- exp(as.numeric(ci_vec))
+     p  <- tryCatch(summary(model)$coefficients[tn, "Pr(>|z|)"], error = function(e) NA_real_)
+     
+     # Extract level: only meaningful if tn != var
+     level <- if (tn == var) NA_character_ else sub(paste0("^", var), "", tn)
+     
+     data.frame(
+       Variable = var,
+       Level    = level,
+       OR       = round(or, 3),
+       CI_lower = round(ci_vec[1], 3),
+       CI_upper = round(ci_vec[2], 3),
+       p_value  = signif(p, 3),
+       N        = nobs(model),
+       row.names = NULL
+     )
+   }
+   
+   do.call(rbind, lapply(terms, one))
+ }
> extract_or_summary <- function(model, vars) {
+   do.call(rbind, lapply(vars, function(v) extract_or_summary_single(model, v)))
+ }
> # Factor conversions
> df$hydrocephalus <- df$clinical_hidrocefalus
> df$IDCI <- as.factor(df$IDCI)
> df$sex_cat <- factor(df$sex, levels = c(1, 2), labels = c("Female", "Male"))
> df$treatment_modality_cat <- factor(df$treatment_modality, 
+                                 levels = c(1, 2), 
+                                 labels = c("Microsurgery", "Endovascular"))
> df$Poor_HH_cat <- factor(df$Poor_HH, levels = c(0, 1), labels = c("No", "Yes"))
> df$IVH_cat <- factor(df$IVH, levels = c(0, 1), labels = c("No", "Yes"))
> df$hydrocephalus_cat <- factor(df$hydrocephalus, levels = c(0, 1), labels = c("No", "Yes"))
> df$cisternal_SAH_cat <- factor(df$cisternal_SAH,
+                            levels = c(1, 2, 3),
+                            labels = c("No_SAH", "Thin_SAH", "Thick_SAH"))
> df$HIC_cat <- factor(df$HIC, levels = c(0, 1), labels = c("No", "Yes"))
> df$subtype_location_cat <- factor(df$subtype_location,
+                               levels = c(1, 2, 3),
+                               labels = c("Classical_HIC", "Intrahemispheric_HIC", "Intrasylvian_HIC"))
> df$Fisher_cat <- factor(df$Fisher, levels = 1:4)
> df$Modified_Fisher_cat <- factor(df$Modified_Fisher, levels = 0:4)
> df$Hunt_Hess_cat <- factor(df$Hunt_Hess, levels = 1:5)
> # Model 1: Cisternal SAH (ordinal 1-3)... 1 = no sah, 2 = thin sah, 3 = thick sah
> model1 <- glm(IDCI ~ cisternal_SAH, data = df, family = binomial)
> # Check if linear regression modelling is better, or if you need to use factors - compare the models
> # If the p-value is NOT significant (e.g., > 0.05): No evidence that the linearity assumption is wrong. Numeric ordinal model is OK.
> # If the p-value IS significant: Factor model fits better → the relationship between cisternal_SAH and IDCI is not linear in log-odds.
> model_ordinal <- glm(IDCI ~ cisternal_SAH, data = df, family = binomial)
> model_categorical <- glm(IDCI ~ cisternal_SAH_cat, data = df, family = binomial)
> lrt <- anova(model_ordinal, model_categorical, test = "Chisq")  # Likelihood ratio test
> p_val <- lrt$`Pr(>Chi)`[2]
> AIC(model_ordinal, model_categorical)                   # Lower AIC is better
                  df      AIC
model_ordinal      2 384.9348
model_categorical  3 385.1804
> cat(if (is.na(p_val)) "Could not extract a valid p-value.\n" else 
+   if (p_val > 0.05) paste0("p = ", round(p_val, 4), " → Not significant. Ordinal model is appropriate.\n") else 
+     paste0("p = ", round(p_val, 4), " → Significant. Use categorical model.\n"))
p = 0.1853 → Not significant. Ordinal model is appropriate.
> # Result: p = 0.185 -> No evidence that the factor model fits significantly better.
> # Ordinal model AIC = 384.93, Categorical model AIC = 385.18; The ordinal model has slightly lower AIC, suggesting better parsimony.
> # The assumption of linearity in log-odds is reasonable. You can now report a single odds ratio per unit increase in SAH severity.
> extract_or_summary(model_ordinal, "cisternal_SAH")
       Variable Level    OR CI_lower CI_upper  p_value   N
1 cisternal_SAH  <NA> 2.724    1.598    4.986 0.000513 494
> # Chi2 and Fisher exact test on effect of cisternal SAH on IDCI
> # Why even these two tests, if we already have logistic regression?
> # Either as a fast screening tool for association, or for confirming regression results.
> # They only check for "Are IDCI and cisternal_SAH statistically dependent?"
> # They do not estimate ORs, adjust for covariances (like hydrocephalus) and they don't allow modelling trend. 
> table <- table(df$IDCI, df$cisternal_SAH)
> # chisq.test(table) # Requires all expected cell counts >=5 -> since there is a 0 in the cell, you need to report Fisher !!
> fisher.test(table)

	Fisher's Exact Test for Count Data

data:  table
p-value = 0.0009538
alternative hypothesis: two.sided

> # Model 2: Intraventricular hemorrhage (IVH); IVH: 0 = no, 1 = yes
> # In a medical journal context, when modeling a binary variable like IVH (0 = No, 1 = Yes) in logistic regression, 
> # the standard and most appropriate approach is to model as a numeric variable (not as a factor). It is mathematically equivalent to using 
> # a factor with two levels — logistic regression automatically interprets 0/1 as reference and effect. Interpretation remains clear:
> # The coefficient (β₁) gives the log-odds difference between IVH = 1 vs IVH = 0. Exponentiating it (exp(β₁)) yields the odds ratio for having IVH.
> model_IVH_ord <- glm(IDCI ~ IVH, data = df, family = binomial)
> extract_or_summary(model_IVH_ord, "IVH")
  Variable Level    OR CI_lower CI_upper p_value   N
1      IVH  <NA> 1.853     1.09    3.123  0.0212 494
> # Model 3: Intraparenchymal hemorrhage (HIC)
> model_HIC_ord <- glm(IDCI ~ HIC, data = df, family = binomial)
> extract_or_summary(model_HIC_ord, "HIC")
  Variable Level    OR CI_lower CI_upper p_value   N
1      HIC  <NA> 1.666    0.941    2.881  0.0723 494
> # ADJUST FOR HYDROCEPHALUS
> # Model 1: Cisternal SAH (ordinal 1-3), adjusted for hydrocephalus
> model1 <- glm(IDCI ~ cisternal_SAH + hydrocephalus, data = df, family = binomial)
> extract_or_summary(model1, c("cisternal_SAH", "hydrocephalus"))
       Variable Level    OR CI_lower CI_upper p_value   N
1 cisternal_SAH  <NA> 2.120    1.212    3.953 0.01210 473
2 hydrocephalus  <NA> 2.353    1.356    4.126 0.00249 473
> # Model 2: Intraventricular hemorrhage (IVH), adjusted for hydrocephalus
> model2 <- glm(IDCI ~ IVH + hydrocephalus, data = df, family = binomial)
> extract_or_summary(model2, c("IVH", "hydrocephalus"))
       Variable Level    OR CI_lower CI_upper p_value   N
1           IVH  <NA> 1.165    0.612    2.201  0.6400 473
2 hydrocephalus  <NA> 2.664    1.423    5.006  0.0022 473
> # Model 3: Intraparenchymal hemorrhage (HIC), adjusted for hydrocephalus
> model3 <- glm(IDCI ~ HIC + hydrocephalus, data = df, family = binomial)
> extract_or_summary(model3, c("HIC", "hydrocephalus"))
       Variable Level    OR CI_lower CI_upper  p_value   N
1           HIC  <NA> 1.379    0.745    2.482 0.293000 473
2 hydrocephalus  <NA> 2.724    1.581    4.746 0.000335 473
> # ADJUST FOR HUNT-HESS
> model1 <- glm(IDCI ~ cisternal_SAH + Hunt_Hess, data = df, family = binomial)
> extract_or_summary(model1, c("cisternal_SAH", "Hunt_Hess"))
       Variable Level    OR CI_lower CI_upper p_value   N
1 cisternal_SAH  <NA> 2.303    1.323    4.277 0.00504 491
2     Hunt_Hess  <NA> 1.340    1.122    1.604 0.00128 491
> model2 <- glm(IDCI ~ IVH + Hunt_Hess, data = df, family = binomial)
> extract_or_summary(model2, c("IVH", "Hunt_Hess"))
   Variable Level    OR CI_lower CI_upper  p_value   N
1       IVH  <NA> 1.172    0.645    2.104 0.597000 491
2 Hunt_Hess  <NA> 1.390    1.149    1.685 0.000712 491
> model3 <- glm(IDCI ~ HIC + Hunt_Hess, data = df, family = binomial)
> extract_or_summary(model3, c("HIC", "Hunt_Hess"))
   Variable Level    OR CI_lower CI_upper  p_value   N
1       HIC  <NA> 1.021    0.545    1.872 0.946000 491
2 Hunt_Hess  <NA> 1.417    1.176    1.712 0.000263 491
> # ADJUST FOR AGE
> model1 <- glm(IDCI ~ cisternal_SAH + age, data = df, family = binomial)
> extract_or_summary(model1, c("cisternal_SAH", "age"))
       Variable Level    OR CI_lower CI_upper  p_value   N
1 cisternal_SAH  <NA> 2.589    1.518    4.741 0.000986 494
2           age  <NA> 1.017    0.998    1.037 0.085300 494
> model2 <- glm(IDCI ~ IVH + age, data = df, family = binomial)
> extract_or_summary(model2, c("IVH", "age"))
  Variable Level    OR CI_lower CI_upper p_value   N
1      IVH  <NA> 1.727    1.009    2.929  0.0436 494
2      age  <NA> 1.018    0.999    1.039  0.0651 494
> model3 <- glm(IDCI ~ HIC + age, data = df, family = binomial)
> extract_or_summary(model3, c("HIC", "age"))
  Variable Level    OR CI_lower CI_upper p_value   N
1      HIC  <NA> 1.634    0.920    2.833  0.0857 494
2      age  <NA> 1.020    1.001    1.040  0.0382 494
> # Adjust for AGE + HUNT_HESS + HYDROCEPHALUS HERE
> model1 <- glm(IDCI ~ cisternal_SAH + age + Hunt_Hess + hydrocephalus, data = df, family = binomial)
> extract_or_summary(model1, c("cisternal_SAH", "age", "Hunt_Hess", "hydrocephalus"))
       Variable Level    OR CI_lower CI_upper p_value   N
1 cisternal_SAH  <NA> 1.939    1.096    3.645  0.0298 470
2           age  <NA> 1.009    0.989    1.030  0.3850 470
3     Hunt_Hess  <NA> 1.305    1.064    1.603  0.0108 470
4 hydrocephalus  <NA> 1.601    0.866    2.974  0.1340 470
> model2 <- glm(IDCI ~ IVH + age + Hunt_Hess + hydrocephalus, data = df, family = binomial)
> extract_or_summary(model2, c("IVH", "age", "Hunt_Hess", "hydrocephalus"))
       Variable Level    OR CI_lower CI_upper p_value   N
1           IVH  <NA> 0.889    0.450    1.734 0.73200 470
2           age  <NA> 1.011    0.990    1.032 0.31000 470
3     Hunt_Hess  <NA> 1.354    1.098    1.671 0.00456 470
4 hydrocephalus  <NA> 1.885    0.960    3.688 0.06420 470
> model3 <- glm(IDCI ~ HIC + age + Hunt_Hess + hydrocephalus, data = df, family = binomial)
> extract_or_summary(model3, c("HIC", "age", "Hunt_Hess", "hydrocephalus"))
       Variable Level    OR CI_lower CI_upper p_value   N
1           HIC  <NA> 0.998    0.514    1.884 0.99400 470
2           age  <NA> 1.011    0.990    1.032 0.31400 470
3     Hunt_Hess  <NA> 1.342    1.079    1.671 0.00816 470
4 hydrocephalus  <NA> 1.795    0.973    3.329 0.06130 470
> # in df add a new vaiable HIC38ml, it is a binary 0 = no, 1 = yes, where 0 means patient has less than 3.8 ml HIC, and 1 means patient has more than or equal to 3.8 ml HIC
> df$HIC38ml_fac <- with(df, ifelse(HIC == 1, ifelse(volume >= 3.8, 1L, 0L), NA_integer_))
> predictors <- c("sex_cat", "age", "treatment_modality_cat", "Hunt_Hess", "Poor_HH",
+                 "Fisher", "Modified_Fisher", "IVH", "cisternal_SAH", "HIC", "HIC38ml_fac",
+                 "CVI", "subtype_location", "volume",
+                 "midline_shift", "hydrocephalus")
> setdiff(predictors, names(df))
character(0)
> str(df[, predictors])
'data.frame':	512 obs. of  16 variables:
 $ sex_cat               : Factor w/ 2 levels "Female","Male": 1 1 1 1 1 1 1 1 1 1 ...
 $ age                   : int  27 65 40 51 63 55 62 38 63 51 ...
 $ treatment_modality_cat: Factor w/ 2 levels "Microsurgery",..: 2 2 2 2 2 2 2 2 2 2 ...
 $ Hunt_Hess             : int  3 1 4 2 1 2 1 2 4 1 ...
 $ Poor_HH               : int  0 0 1 0 0 0 0 0 1 0 ...
 $ Fisher                : int  3 3 3 3 1 2 4 4 3 3 ...
 $ Modified_Fisher       : int  3 3 3 3 0 1 4 3 3 3 ...
 $ IVH                   : int  0 0 0 0 0 0 1 0 0 0 ...
 $ cisternal_SAH         : int  3 3 3 3 1 2 3 3 3 3 ...
 $ HIC                   : int  0 0 0 0 0 0 0 1 0 0 ...
 $ HIC38ml_fac           : int  NA NA NA NA NA NA NA 0 NA NA ...
 $ CVI                   : int  1 0 0 0 0 0 0 1 0 0 ...
 $ subtype_location      : int  NA NA NA NA NA NA NA 1 NA NA ...
 $ volume                : num  NA NA NA NA NA NA NA 1.2 NA NA ...
 $ midline_shift         : int  0 0 0 1 4 1 1 0 0 0 ...
 $ hydrocephalus         : int  1 0 1 1 0 0 0 0 1 0 ...
> # debugging
> bad <- list()
> ok  <- list()
> for (var in predictors) {
+   model <- glm(reformulate(var, response = "IDCI"), data = df, family = binomial)
+   res <- try(extract_or_summary(model, var), silent = TRUE)
+   if (inherits(res, "try-error")) {
+     bad[[var]] <- list(error=res, model=model)
+     message("❌ Failed: ", var)
+   } else {
+     ok[[var]] <- res
+     message("✅ OK: ", var)
+   }
+ }
✅ OK: sex_cat
✅ OK: age
✅ OK: treatment_modality_cat
✅ OK: Hunt_Hess
✅ OK: Poor_HH
✅ OK: Fisher
✅ OK: Modified_Fisher
✅ OK: IVH
✅ OK: cisternal_SAH
✅ OK: HIC
✅ OK: HIC38ml_fac
✅ OK: CVI
✅ OK: subtype_location
✅ OK: volume
✅ OK: midline_shift
✅ OK: hydrocephalus
There were 12 warnings (use warnings() to see them)
> show_problem <- function(var, model) {
+   message("\n--- Diagnostics for: ", var, " ---")
+   
+   # 2a) How many complete cases?
+   cc <- complete.cases(df[, c("IDCI", var)])
+   message("Complete cases used: ", sum(cc))
+   
+   # 2b) Coefficients actually in the model
+   cn <- names(coef(model))
+   message("Coefficient names: ", paste(cn, collapse=", "))
+   
+   # Does the model have any term beyond the intercept?
+   if (length(setdiff(cn, "(Intercept)")) == 0L) {
+     message("• No estimable coefficient beyond intercept (single level or no variance).")
+   }
+   
+   # 2c) Does your requested term exist?
+   wanted <- var
+   present <- wanted %in% cn || any(startsWith(setdiff(cn, "(Intercept)"), paste0(var)))
+   message("Requested term found in coefficients? ", present)
+   
+   # 2d) Levels / variance after NA drop
+   if (is.factor(df[[var]])) {
+     levs <- levels(droplevels(df[[var]][cc]))
+     message("Levels after NA drop: ", paste(levs, collapse=", "))
+     if (length(levs) < 2) message("• Factor has <2 levels among complete cases.")
+     # Cross-tab with outcome to spot separation
+     print(table(IDCI=df$IDCI[cc], X=droplevels(df[[var]][cc])))
+   } else {
+     v <- var(df[[var]][cc], na.rm = TRUE)
+     message("Variance (numeric) among complete cases: ", v)
+     if (!is.finite(v) || v == 0) message("• No variance in numeric predictor.")
+   }
+   
+   # 2e) Try confint to see the precise failure
+   # Pick the first non-intercept coefficient if any
+   term_names <- setdiff(cn, "(Intercept)")
+   if (length(term_names)) {
+     tn <- term_names[1]
+     message("Trying confint() on term: ", tn)
+     print(try(suppressMessages(confint(model, parm = tn)), silent = TRUE))
+   }
+ }
> # Run diagnostics for each failed var
> lapply(names(bad), function(v) show_problem(v, bad[[v]]$model))
list()
> # Store all univariate results
> univariate_results <- do.call(rbind, lapply(predictors, function(var) {
+   model <- glm(as.formula(paste("IDCI ~", var)), data = df, family = binomial)
+   extract_or_summary(model, var)
+ }))
There were 12 warnings (use warnings() to see them)
> print(format(univariate_results, scientific = FALSE, digits = 4), row.names = FALSE)
               Variable        Level                           OR CI_lower CI_upper   p_value   N
                sex_cat         Male                        0.918    0.528    1.559 0.7560000 507
                    age           NA                        1.021    1.002    1.041 0.0317000 507
 treatment_modality_cat Endovascular                        3.630    1.295   15.160 0.0334000 507
              Hunt_Hess           NA                        1.418    1.197    1.685 0.0000597 504
                Poor_HH           NA                        2.552    1.499    4.319 0.0004950 504
                 Fisher           NA                        1.924    1.387    2.748 0.0001650 494
        Modified_Fisher           NA                        1.669    1.310    2.171 0.0000660 494
                    IVH           NA                        1.853    1.090    3.123 0.0212000 494
          cisternal_SAH           NA                        2.724    1.598    4.986 0.0005130 494
                    HIC           NA                        1.666    0.941    2.881 0.0723000 494
            HIC38ml_fac           NA                        0.190    0.068    0.516 0.0011500 116
                    CVI           NA 118848045692200587104660.000    0.000      Inf 0.9990000 507
       subtype_location           NA                        1.047    0.551    1.909 0.8840000 117
                 volume           NA                        0.988    0.954    1.014 0.4070000 116
          midline_shift           NA                        1.023    0.932    1.107 0.6030000 479
          hydrocephalus           NA                        2.990    1.754    5.157 0.0000643 484
> # Evaluation of Hunt-Hess effect on IDCI numeric vs as a factor.
> # Best practice to model it as ordinal numeric. However, you can also model it as a factor, if: You don’t want to assume linearity (e.g., maybe HH 3 is much worse than 2, but 4 isn’t worse than 3).
> model_HH_ord <- glm(IDCI ~ Hunt_Hess, data = df, family = binomial)
> extract_or_summary(model_HH_ord)
Error in extract_or_summary(model_HH_ord) : 
  argument "vars" is missing, with no default

> model_HH_cat <- glm(IDCI ~ Hunt_Hess_cat, data = df, family = binomial)
> extract_or_summary_cat(model_HH_cat)
               Estimate Std.Error z.value  Pr...z..    OR Sig
(Intercept)     -2.5455    0.2998  -8.491 2.044e-17 0.078 ***
Hunt_Hess_cat2   0.1032    0.4456   0.232 8.169e-01 1.109    
Hunt_Hess_cat3   1.1437    0.4096   2.792 5.231e-03 3.138  **
Hunt_Hess_cat4   1.4777    0.4605   3.209 1.331e-03 4.383  **
Hunt_Hess_cat5   1.2273    0.3957   3.102 1.925e-03 3.412  **
> lrt <- anova(model_HH_ord, model_HH_cat, test = "Chisq")  # Likelihood ratio test
> p_val <- lrt$`Pr(>Chi)`[2]
> AIC(model_HH_ord, model_HH_cat)                   # Lower AIC is better
             df      AIC
model_HH_ord  2 386.5030
model_HH_cat  5 387.8891
> # Evaluation of Fisher effect on IDCI numeric vs as a factor.
> model_Fisher_ord <- glm(IDCI ~ Fisher, data = df, family = binomial)
> extract_or_summary(model_Fisher_ord)
Error in extract_or_summary(model_Fisher_ord) : 
  argument "vars" is missing, with no default

> # OR = 1.924, 95% CI = [1.387, 2.748], p = 0.000165 -> Each 1-point increase in Fisher grade is associated with 1.92× higher odds of IDCI.
> model_Fisher_cat <- glm(IDCI ~ Fisher_cat, data = df, family = binomial)
> extract_or_summary_cat(model_Fisher_cat)
            Estimate Std.Error z.value Pr...z..      OR Sig
(Intercept) -17.5661  824.9206  -0.021   0.9830       0    
Fisher_cat2  14.6304  824.9207   0.018   0.9858 2259017    
Fisher_cat3  15.9021  824.9207   0.019   0.9846 8057730    
Fisher_cat4  16.1144  824.9207   0.020   0.9844 9963027    
> lrt <- anova(model_Fisher_ord, model_Fisher_cat, test = "Chisq")
> p_val <- lrt$`Pr(>Chi)`[2]
> p_val
[1] 0.09620277
> AIC(model_Fisher_ord, model_Fisher_cat)  
                 df      AIC
model_Fisher_ord  2 383.3628
model_Fisher_cat  4 382.6802
> # No evidence that the factor model fits better than the ordinal one. -> use ordinal model
> # Estimate Std.Error z.value Pr...z..      OR Sig
> # (Intercept) -17.5661  824.9206  -0.021   0.9830       0    
> # Fisher_cat2  14.6304  824.9207   0.018   0.9858 2259017    
> # Fisher_cat3  15.9021  824.9207   0.019   0.9846 8057730    
> # Fisher_cat4  16.1144  824.9207   0.020   0.9844 9963027    
> # -> None of the Fisher_cat levels are statistically significant. 
> # Extremely wide SEs and near-zero z-values suggest quasi-complete separation or data sparsity in some levels.
> # The model is unstable — the extremely high odds ratios are not meaningful here. -> there is data separation issue.
> table(df$Fisher_cat, df$IDCI)
   
      0   1
  1  23   0
  2 113   6
  3 132  25
  4 158  37
> prop.table(table(df$Fisher_cat, df$IDCI), margin = 1)
   
             0          1
  1 1.00000000 0.00000000
  2 0.94957983 0.05042017
  3 0.84076433 0.15923567
  4 0.81025641 0.18974359
> # tables show data separation
> library(logistf)
> model_firth <- logistf(IDCI ~ Fisher_cat, data = df)
> summary(model_firth)
logistf(formula = IDCI ~ Fisher_cat, data = df)

Model fitted by Penalized ML
Coefficients:
                  coef se(coef) lower 0.95 upper 0.95      Chisq            p method
(Intercept) -3.8501476 1.429179 -8.6941275  -1.878953 28.4103534 9.813906e-08      2
Fisher_cat2  0.9901469 1.484995 -1.2027602   5.873526  0.5826573 4.452726e-01      2
Fisher_cat3  2.2022434 1.445446  0.1686014   7.057759  4.7586003 2.915225e-02      2
Fisher_cat4  2.4087339 1.440669  0.3935358   7.260864  6.2692566 1.228507e-02      2

Method: 1-Wald, 2-Profile penalized log-likelihood, 3-None

Likelihood ratio test=17.93863 on 3 df, p=0.0004528558, n=494
Wald test = 178.6224 on 3 df, p = 0
> # mvm_1 (mixed, based on significance): age, Hunt-Hess, IVH, cisternal_SAH, HIC, hydrocephalus
> mvm_1 <- glm(IDCI ~ age + Hunt_Hess + IVH + cisternal_SAH + HIC + hydrocephalus, data = df, family = binomial)
> summary(mvm_1)

Call:
glm(formula = IDCI ~ age + Hunt_Hess + IVH + cisternal_SAH + 
    HIC + hydrocephalus, family = binomial, data = df)

Coefficients:
               Estimate Std. Error z value Pr(>|z|)    
(Intercept)   -5.089364   0.994103  -5.120 3.06e-07 ***
age            0.009244   0.010513   0.879   0.3792    
Hunt_Hess      0.261165   0.113523   2.301   0.0214 *  
IVH           -0.052923   0.353862  -0.150   0.8811    
cisternal_SAH  0.662595   0.306653   2.161   0.0307 *  
HIC            0.073380   0.339727   0.216   0.8290    
hydrocephalus  0.494387   0.346786   1.426   0.1540    
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

(Dispersion parameter for binomial family taken to be 1)

    Null deviance: 374.07  on 469  degrees of freedom
Residual deviance: 344.33  on 463  degrees of freedom
  (42 observations deleted due to missingness)
AIC: 358.33

Number of Fisher Scoring iterations: 5

> # check multicollinearity
> library(car)
Loading required package: carData
> vif(mvm_1) # # VIF > 5–10 indicates multicollinearity; drop or combine variables with high VIFs
          age     Hunt_Hess           IVH cisternal_SAH           HIC hydrocephalus 
     1.050167      1.460160      1.548786      1.066165      1.247124      1.544081 
> # Thus: Hunt_Hess is a confounder of the relationship between hydrocephalus and IDCI.
> # Patients with more severe neurological status (higher Hunt-Hess) are more likely to have hydrocephalus
> # Hunt-Hess “captures” part of the predictive value that would otherwise be attributed to hydrocephalus
> # So hydrocephalus appears non-significant (its unique contribution is reduced)
> #
> # What to do?
> #   - keep both
> #   - drop Hunt-Hess
> #   - drop hydrocephalus
> #   - use a causal diagram
> summary(glm(IDCI ~ hydrocephalus, data = df, family = binomial))  # crude effect

Call:
glm(formula = IDCI ~ hydrocephalus, family = binomial, data = df)

Coefficients:
              Estimate Std. Error z value Pr(>|z|)    
(Intercept)    -2.3671     0.2013 -11.761  < 2e-16 ***
hydrocephalus   1.0952     0.2741   3.996 6.43e-05 ***
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

(Dispersion parameter for binomial family taken to be 1)

    Null deviance: 378.11  on 483  degrees of freedom
Residual deviance: 361.92  on 482  degrees of freedom
  (28 observations deleted due to missingness)
AIC: 365.92

Number of Fisher Scoring iterations: 5

> summary(glm(IDCI ~ hydrocephalus + Hunt_Hess, data = df, family = binomial))  # adjusted

Call:
glm(formula = IDCI ~ hydrocephalus + Hunt_Hess, family = binomial, 
    data = df)

Coefficients:
              Estimate Std. Error z value Pr(>|z|)    
(Intercept)    -3.0149     0.3170  -9.511  < 2e-16 ***
hydrocephalus   0.6657     0.3093   2.153  0.03136 *  
Hunt_Hess       0.3024     0.1023   2.956  0.00312 ** 
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

(Dispersion parameter for binomial family taken to be 1)

    Null deviance: 377.25  on 480  degrees of freedom
Residual deviance: 352.63  on 478  degrees of freedom
  (31 observations deleted due to missingness)
AIC: 358.63

Number of Fisher Scoring iterations: 5

> # Stepwise selection:
> step_model <- step(mvm_1, direction = "both")
Start:  AIC=358.33
IDCI ~ age + Hunt_Hess + IVH + cisternal_SAH + HIC + hydrocephalus

                Df Deviance    AIC
- IVH            1   344.35 356.35
- HIC            1   344.37 356.37
- age            1   345.10 357.10
<none>               344.33 358.33
- hydrocephalus  1   346.35 358.35
- cisternal_SAH  1   349.50 361.50
- Hunt_Hess      1   349.61 361.61

Step:  AIC=356.35
IDCI ~ age + Hunt_Hess + cisternal_SAH + HIC + hydrocephalus

                Df Deviance    AIC
- HIC            1   344.38 354.38
- age            1   345.11 355.11
<none>               344.35 356.35
- hydrocephalus  1   346.62 356.62
+ IVH            1   344.33 358.33
- cisternal_SAH  1   349.63 359.63
- Hunt_Hess      1   349.65 359.65

Step:  AIC=354.38
IDCI ~ age + Hunt_Hess + cisternal_SAH + hydrocephalus

                Df Deviance    AIC
- age            1   345.14 353.14
<none>               344.38 354.38
- hydrocephalus  1   346.64 354.64
+ HIC            1   344.35 356.35
+ IVH            1   344.37 356.37
- cisternal_SAH  1   349.63 357.63
- Hunt_Hess      1   350.88 358.88

Step:  AIC=353.14
IDCI ~ Hunt_Hess + cisternal_SAH + hydrocephalus

                Df Deviance    AIC
<none>               345.14 353.14
- hydrocephalus  1   347.81 353.81
+ age            1   344.38 354.38
+ HIC            1   345.11 355.11
+ IVH            1   345.14 355.14
- cisternal_SAH  1   350.65 356.65
- Hunt_Hess      1   352.16 358.16
> summary(step_model)

Call:
glm(formula = IDCI ~ Hunt_Hess + cisternal_SAH + hydrocephalus, 
    family = binomial, data = df)

Coefficients:
              Estimate Std. Error z value Pr(>|z|)    
(Intercept)    -4.6397     0.8464  -5.482 4.21e-08 ***
Hunt_Hess       0.2741     0.1036   2.646  0.00815 ** 
cisternal_SAH   0.6776     0.3046   2.225  0.02609 *  
hydrocephalus   0.5065     0.3105   1.632  0.10278    
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

(Dispersion parameter for binomial family taken to be 1)

    Null deviance: 374.07  on 469  degrees of freedom
Residual deviance: 345.14  on 466  degrees of freedom
  (42 observations deleted due to missingness)
AIC: 353.14

Number of Fisher Scoring iterations: 5

> # LASSO: 
> library(glmnet)
Loading required package: Matrix
Loaded glmnet 4.1-8
> df_model <- df[, c("IDCI", "age", "Hunt_Hess", "IVH", "cisternal_SAH", "HIC", "hydrocephalus")]
> df_model <- na.omit(df_model)  # drop missing
> x <- model.matrix(IDCI ~ . - 1, data = df_model)  # predictors
> y <- df_model$IDCI
> # run cross-validate lasso:
> cv_lasso <- cv.glmnet(x, y, alpha = 1, family = "binomial")
> plot(cv_lasso)
> coef(cv_lasso, s = "lambda.min")
7 x 1 sparse Matrix of class "dgCMatrix"
                       s1
(Intercept)   -3.77922241
age            0.00180559
Hunt_Hess      0.22299939
IVH            .         
cisternal_SAH  0.40604857
HIC            .         
hydrocephalus  0.36687548
> # Running both models (step, LASSO) on the same validation metrics:
> library(pROC)
Type 'citation("pROC")' for a citation.

Attaching package: ‘pROC’

The following objects are masked from ‘package:stats’:

    cov, smooth, var
> pred_step <- predict(step_model, type = "response")
> pred_lasso <- predict(cv_lasso, newx = x, s = "lambda.min", type = "response")
> # compare AUC
> roc_step <- roc(df_model$IDCI, pred_step)
Setting levels: control = 0, case = 1
Setting direction: controls < cases
> roc_lasso <- roc(df_model$IDCI, as.vector(pred_lasso))
Setting levels: control = 0, case = 1
Setting direction: controls < cases
> auc(roc_step)
Area under the curve: 0.7081
> auc(roc_lasso)
Area under the curve: 0.7098
> # Now, construct a model with age, Hunt_Hess, cisternal_SAH and hydrocephalus
> # and perform internal validation on the model.
> mvm_2 <- glm(IDCI ~ age + Hunt_Hess + cisternal_SAH + hydrocephalus, 
+              data = df_model, family = binomial)
> summary(mvm_2)

Call:
glm(formula = IDCI ~ age + Hunt_Hess + cisternal_SAH + hydrocephalus, 
    family = binomial, data = df_model)

Coefficients:
               Estimate Std. Error z value Pr(>|z|)    
(Intercept)   -5.082347   0.992394  -5.121 3.03e-07 ***
age            0.009114   0.010498   0.868   0.3853    
Hunt_Hess      0.266112   0.104386   2.549   0.0108 *  
cisternal_SAH  0.662069   0.304651   2.173   0.0298 *  
hydrocephalus  0.470664   0.313687   1.500   0.1335    
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

(Dispersion parameter for binomial family taken to be 1)

    Null deviance: 374.07  on 469  degrees of freedom
Residual deviance: 344.38  on 465  degrees of freedom
AIC: 354.38

Number of Fisher Scoring iterations: 5

> # Cross-validation
> library(caret)
Loading required package: ggplot2
Loading required package: lattice
Warning message:
package ‘caret’ was built under R version 4.5.1 

> # Convert to factor for caret
> df_model$IDCI <- factor(ifelse(df_model$IDCI == 1, "Yes", "No"))
> # Set up 10-fold CV
> ctrl <- trainControl(method = "cv", number = 10, classProbs = TRUE, summaryFunction = twoClassSummary)
> cv_model <- train(IDCI ~ age + Hunt_Hess + cisternal_SAH + hydrocephalus, 
+                   data = df_model, method = "glm", family = "binomial", 
+                   metric = "ROC", trControl = ctrl)
> print(cv_model)
Generalized Linear Model 

470 samples
  4 predictor
  2 classes: 'No', 'Yes' 

No pre-processing
Resampling: Cross-Validated (10 fold) 
Summary of sample sizes: 423, 423, 424, 422, 423, 424, ... 
Resampling results:

  ROC        Sens  Spec
  0.6910351  1     0   

> # TWO ERRORS HERE:
> # (1): Warning message: glm.fit: algorithm did not converge, output: Estimate Std. Error z value Pr(>|z|) = all 0 or 1
> #   All estimates are either near-zero or enormous, with huge standard errors
> #   The model’s null deviance is 0, residual deviance is nearly zero → this is a classic sign of perfect separation
> #   -> leads to overfitting
> # Solutions:
> #   a. Use Firth's penalized logistic regression
> #   b. Drop variables that may cause separation: inspect cross-tabulations (e.g. table(df_model$IDCI, df_model$hydrocephalus)) -> if any cell has 0 observations -> drop
> #
> # Inspecting variables via tables:
> table(df_model$IDCI, df_model$hydrocephalus)
     
        0   1
  No  274 132
  Yes  27  37
> table(df_model$IDCI, df_model$cisternal_SAH)
     
        1   2   3
  No   24 156 226
  Yes   0  15  49
> table(df_model$IDCI, df_model$age)
     
      18 21 24 25 26 27 29 30 31 32 33 34 35 36 37 38 39 40 41 42 43 44 45 46 47 48 49 50 51 52 53 54 55 56 57 58 59 60 61 62 63 64 65 66 67 68 69 70 71 72 73 74 75 76 77 78
  No   1  1  1  2  2  2  4  1  8  2  2  2  0  5  3  6  9  4  7 10  9  5 10  5 10 16  9 10 15  8 10 10 14  9 11 14 11  8  8 16 13  7 15  6 12  7  6  2  5  7  5  3  5  4  4  3
  Yes  0  0  0  0  0  2  0  1  0  0  0  2  1  0  0  2  2  0  0  1  0  1  1  2  1  0  1  1  0  0  1  4  1  1  1  4  1  1  1  3  2  1  1  1  1  1  1  2  1  4  0  2  0  1  3  2
     
      79 80 81 82 83 84 85 86 87 89 90
  No   8  2  2  1  3  1  2  0  1  1  1
  Yes  0  3  0  0  1  0  0  1  0  0  0
> table(df_model$IDCI, df_model$Hunt_Hess)
     
        1   2   3   4   5
  No  145 111  62  28  60
  Yes  11   9  15  11  18
> # Cisternal SAH has 0 in one cell:
> #       1   2   3
> # No   24 156 226
> # Yes   0  15  49
> # The maximum likelihood estimate (MLE) cannot converge, because it would need to drive the coefficient for cisternal_SAH = 1 toward −∞, and others toward +∞.
> #
> # Solution: Firth's regression
> #   - specifically designed to handle complete and quasi-complete separation
> #   - avoids infinite estimates and huge standard errors
> library(logistf)
> model_firth <- logistf(IDCI ~ age + Hunt_Hess + cisternal_SAH + hydrocephalus, data = df_model)
> summary(model_firth)
logistf(formula = IDCI ~ age + Hunt_Hess + cisternal_SAH + hydrocephalus, 
    data = df_model)

Model fitted by Penalized ML
Coefficients:
                      coef   se(coef)  lower 0.95  upper 0.95      Chisq            p method
(Intercept)   -4.947040125 0.96592521 -6.96717869 -3.12278672 32.6896026 1.081140e-08      2
age            0.008910984 0.01028859 -0.01140755  0.02948079  0.7368311 3.906779e-01      2
Hunt_Hess      0.262269621 0.10243822  0.05983062  0.46606912  6.4372081 1.117542e-02      2
cisternal_SAH  0.634231551 0.29634249  0.07222654  1.25498952  4.9445833 2.617255e-02      2
hydrocephalus  0.464351723 0.30803862 -0.14399263  1.07725485  2.2400589 1.344759e-01      2

Method: 1-Wald, 2-Profile penalized log-likelihood, 3-None

Likelihood ratio test=29.09586 on 4 df, p=7.474596e-06, n=470
Wald test = 168.4759 on 4 df, p = 0
> #Hunt_Hess      0.262269621 0.10243822  0.05983062  0.46606912       6.4372081    0.01117542       2
> #cisternal_SAH  0.634231551 0.29634249  0.07222654  1.25498952       4.9445833    0.02617255       2
> #hydrocephalus  0.464351723 0.30803862 -0.14399263  1.07725485       2.2400589    0.1344759        2
> # The model is valid and stable (no convergence issues).
> #
> # Unfortunately, Firth's penalized regression (logistf) is not natively supported by the caret or tidymodels ecosystem
> # -> MANUAL K-FOLD CROSS VALIDATION
> #      Split the data into k folds (e.g., 10)
> #      For each fold: fit the Firth model on training data -> predict probability on the held-out test fold -> compute AUC for that fold
> #      Aggregate AUCs across foflds 
> library(logistf)
> library(pROC)
> library(dplyr)

Attaching package: ‘dplyr’

The following object is masked from ‘package:car’:

    recode

The following objects are masked from ‘package:stats’:

    filter, lag

The following objects are masked from ‘package:base’:

    intersect, setdiff, setequal, union

Warning message:
package ‘dplyr’ was built under R version 4.5.1 

> set.seed(42)
> k <- 10
> df_model$IDCI_numeric <- ifelse(df_model$IDCI == "Yes", 1, 0)
> folds <- createFolds(df_model$IDCI_numeric, k = k, list = TRUE)
> auc_folds <- numeric(k)
> sens_folds <- numeric(k)
> spec_folds <- numeric(k)
> for (i in 1:k) {
+   test_idx <- folds[[i]]
+   train_data <- df_model[-test_idx, ]
+   test_data <- df_model[test_idx, ]
+   
+   # Fit Firth model
+   fit <- logistf(IDCI_numeric ~ age + Hunt_Hess + cisternal_SAH + hydrocephalus, data = train_data)
+   
+   # Predict probabilities
+   pred_probs <- predict(fit, newdata = test_data, type = "response")
+   
+   # Classify using threshold = 0.5
+   pred_class <- ifelse(pred_probs > 0.5, 1, 0)
+   true_class <- test_data$IDCI_numeric
+   
+   # AUC
+   roc_obj <- roc(true_class, pred_probs, quiet = TRUE)
+   auc_folds[i] <- auc(roc_obj)
+   
+   # Confusion matrix
+   cm <- table(factor(pred_class, levels = c(0, 1)),
+               factor(true_class, levels = c(0, 1)))
+   TP <- cm[2, 2]
+   TN <- cm[1, 1]
+   FP <- cm[2, 1]
+   FN <- cm[1, 2]
+   
+   sens_folds[i] <- ifelse((TP + FN) == 0, NA, TP / (TP + FN))  # Sensitivity
+   spec_folds[i] <- ifelse((TN + FP) == 0, NA, TN / (TN + FP))  # Specificity
+ }
> mean_auc <- mean(auc_folds)
> ci_auc <- quantile(auc_folds, c(0.025, 0.975))
> mean_sens <- mean(sens_folds, na.rm = TRUE)
> mean_spec <- mean(spec_folds, na.rm = TRUE)
> # Report
> cat("10-fold CV (Firth model):\n",
+     "AUC:", round(mean_auc, 3), "\n",
+     "95% CI for AUC:", round(ci_auc[1], 3), "-", round(ci_auc[2], 3), "\n",
+     "Mean Sensitivity:", round(mean_sens, 3), "\n",
+     "Mean Specificity:", round(mean_spec, 3), "\n")
10-fold CV (Firth model):
 AUC: 0.699 
 95% CI for AUC: 0.519 - 0.923 
 Mean Sensitivity: 0 
 Mean Specificity: 1 
> # Fix: Consider stratified k-fold CV, where each fold keeps similar proportions of infarct cases.
> library(caret)  # for stratified folds
> df_model$IDCI_numeric <- ifelse(df_model$IDCI == "Yes", 1, 0)  # Ensure binary numeric outcome
> folds <- createFolds(df_model$IDCI_numeric, k = k, list = TRUE)
> auc_folds <- numeric(k)
> sensitivity_folds <- numeric(k)
> specificity_folds <- numeric(k)
> for (i in 1:k) {
+   test_idx <- folds[[i]]
+   train_data <- df_model[-test_idx, ]
+   test_data <- df_model[test_idx, ]
+   
+   # Fit Firth model
+   fit <- logistf(IDCI_numeric ~ age + Hunt_Hess + cisternal_SAH + hydrocephalus, data = train_data)
+   
+   # Predict
+   pred_probs <- predict(fit, newdata = test_data, type = "response")
+   pred_class <- ifelse(pred_probs >= 0.5, 1, 0)
+   
+   # AUC
+   roc_obj <- roc(test_data$IDCI_numeric, pred_probs, quiet = TRUE)
+   auc_folds[i] <- auc(roc_obj)
+   
+   # Confusion matrix with safe extraction
+   cm <- table(factor(pred_class, levels = 0:1),
+               factor(test_data$IDCI_numeric, levels = 0:1))
+   
+   TP <- ifelse(!is.na(cm["1", "1"]), cm["1", "1"], 0)
+   TN <- ifelse(!is.na(cm["0", "0"]), cm["0", "0"], 0)
+   FP <- ifelse(!is.na(cm["1", "0"]), cm["1", "0"], 0)
+   FN <- ifelse(!is.na(cm["0", "1"]), cm["0", "1"], 0)
+   
+   # Handle divide-by-zero safely
+   sensitivity_folds[i] <- if ((TP + FN) > 0) TP / (TP + FN) else NA
+   specificity_folds[i] <- if ((TN + FP) > 0) TN / (TN + FP) else NA
+ }
> # Aggregate metrics
> mean_auc <- mean(auc_folds)
> ci_auc <- quantile(auc_folds, c(0.025, 0.975))
> mean_sens <- mean(sensitivity_folds, na.rm = TRUE)
> mean_spec <- mean(specificity_folds, na.rm = TRUE)
> # Output
> cat("Stratified 10-fold CV (Firth model):\n",
+     "AUC:", round(mean_auc, 3), 
+     "\n95% CI:", round(ci_auc[1], 3), "-", round(ci_auc[2], 3), "\n",
+     "Sensitivity:", round(mean_sens, 3), "\n",
+     "Specificity:", round(mean_spec, 3), "\n")
Stratified 10-fold CV (Firth model):
 AUC: 0.674 
95% CI: 0.476 - 0.848 
 Sensitivity: 0 
 Specificity: 1 
> # Stratified 10-fold CV AUC (Firth model): 0.672 
> # 95% CI: 0.522 - 0.798 
> #
> # Still wide CI -> repeat stratified cross-validation multiple times (e.g. 10x10 CV)
> repeats <- 10
> k <- 10
> set.seed(42)
> auc_all <- c()
> for (r in 1:repeats) {
+   folds <- createFolds(df_model$IDCI_numeric, k = k, list = TRUE)
+   for (i in 1:k) {
+     test_idx <- folds[[i]]
+     train_data <- df_model[-test_idx, ]
+     test_data <- df_model[test_idx, ]
+     
+     fit <- logistf(IDCI_numeric ~ age + Hunt_Hess + cisternal_SAH + hydrocephalus, data = train_data)
+     pred_probs <- predict(fit, newdata = test_data, type = "response")
+     roc_obj <- roc(test_data$IDCI_numeric, pred_probs, quiet = TRUE)
+     auc_all <- c(auc_all, auc(roc_obj))
+   }
+ }
> mean_auc <- mean(auc_all)
> ci_auc <- quantile(auc_all, c(0.025, 0.975))
> cat("Repeated stratified 10-fold CV (Firth):\n",
+     "Mean AUC:", round(mean_auc, 3), "\n",
+     "95% CI:", round(ci_auc[1], 3), "-", round(ci_auc[2], 3), "\n")
Repeated stratified 10-fold CV (Firth):
 Mean AUC: 0.692 
 95% CI: 0.502 - 0.92 
> #  Mean AUC: 0.692 
> #  95% CI: 0.502 - 0.92 
> #  Model is still unbalanced. 
> #  You have 61 positive cases out of 470 (13%) → very imbalanced. In some folds, there are very few positives, which destabilizes AUC estimation.
> #  In 10-fold CV, each test fold has only ~6 positive cases → ROC curve is sensitive to small variations.
> #
> # -> Bootstrapping often gives more stable estimates with small datasets:
> library(boot)
Attaching package: ‘boot’

The following object is masked from ‘package:lattice’:

    melanoma

The following object is masked from ‘package:car’:

    logit
> # Define bootstrap function
> auc_fn <- function(data, indices) {
+   d <- data[indices, ]
+   fit <- logistf(IDCI_numeric ~ age + Hunt_Hess + cisternal_SAH + hydrocephalus, data = d)
+   preds <- predict(fit, newdata = d, type = "response")
+   roc_obj <- roc(d$IDCI_numeric, preds, quiet = TRUE)
+   return(auc(roc_obj))
+ }
> set.seed(42)
> boot_results <- boot(df_model, auc_fn, R = 1000)
> mean_auc <- mean(boot_results$t)
> ci_auc <- boot.ci(boot_results, type = "perc")
> cat("Bootstrap validation (Firth model):\n",
+     "Mean AUC:", round(mean_auc, 3), "\n",
+     "95% CI:", round(ci_auc$percent[4], 3), "-", round(ci_auc$percent[5], 3), "\n")
Bootstrap validation (Firth model):
 Mean AUC: 0.719 
 95% CI: 0.661 - 0.779 
> # calibration assessment (Hosmer-Lemeshow):
> # H-L test evaluates how well predicted probabilities match observed outcomes across groups (usually deciles) of predicted risk.
> # It divides the data into g groups (here g = 10), sorts them by predicted probability, and compares observed vs expected IDCI frequencies within each group.
> library(ResourceSelection)
ResourceSelection 0.3-6 	 2023-06-27
Warning message:
package ‘ResourceSelection’ was built under R version 4.5.1 
> hoslem.test(as.numeric(df_model$IDCI) - 1, predict(mvm_2, type = "response"), g = 10)

	Hosmer and Lemeshow goodness of fit (GOF) test

data:  as.numeric(df_model$IDCI) - 1, predict(mvm_2, type = "response")
X-squared = 7.621, df = 8, p-value = 0.4713

> # Result: X-squared = 7.621, df = 8, p-value = 0.4713
> # The model fits the data well in terms of calibration.
> # There is no statistically significant difference between the predicted probabilities and the observed outcomes across risk deciles.
> # Report this result in your paper as:
> "Hosmer–Lemeshow test indicated good calibration (χ² = 7.62, df = 8, p = 0.47).”
+ # Result: X-squared = 7.621, df = 8, p-value = 0.4713
+ # The model fits the data well in terms of calibration.
+ # There is no statistically significant difference between the predicted probabilities and the observed outcomes across risk deciles.
+ # Report this result in your paper as:
+ "Hosmer–Lemeshow test indicated good calibration (χ² = 7.62, df = 8, p = 0.47).”
```