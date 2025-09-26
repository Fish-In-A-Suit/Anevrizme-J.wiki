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