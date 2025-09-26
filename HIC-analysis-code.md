```r
# Evaluate if HIC can have an effect on IDCI

# Jure Pešak pregled literature in razmisleki:
# Pri izključno radiološkem modelu (na prvvem CTju ob sprejemu), kjer se orginalno upošteva obsežnost SAH (Fisher et al) se je nato 
# izboljšal model z upoštevanjem intraventikularne krvavitve (modified Fisher... Classen et all), nato so naprej razmišljali še s HIC (Platz et all).
#   1. Fisher et all je potrdil prediktor SAHa
#   2. Classen et all je podrdil prediktroja SAH in IVH, ne pa HIC
#   3. Platz et all je podrdil prediktorje SAH, IVH in HIC (ni napravil AUC da bi videl koliko je izboljšal model)
#
# Lahko mi pri HICu preverimo še enkrat signifikantnost... Preveri na več načinov:
# Ali prisotnost HIC (DA/NE), kjer so HIC-i v skupini DA/NE razdeljeni ne glede na tip in velikost, vpliva na IDCI
# Ali se kaj spremeni, če se upošteva:
#   - subtip (1,2,3... v osnovi klasični parenhimski(1) vs intracisternalni dodatno (2+3), ali samo 1 vs 3 (klasični vs intrasilvični)...
#     ideja je, da če ima HIC kontakt s cisternami, se izplavljajo razgrajeni produkti krvi v cisterne ki sicer povzročajo vazospazem
#   - velikost oz volumen (Classen et all so jih gledali vsaj 5ml, vsaj 10ml in vsaj 20ml (skratka kumulativno vsi v prvi skupini, nato pa 
#     srednjeveliki ali veliki in v zadni skupini samo največji)... večji kot je volumen, več je produktov, ki se izplavljajo, poleg tega zelo veliki hematomi stiskajo žile

# Helper functions
anova_shrink <- function(model, test = "LRT", digits = getOption("digits")) {
  a <- anova(model, test = test)          # class "anova"
  tab <- as.data.frame(a)                  # convert to plain data.frame
  
  # Keep only the standard columns (some models may miss one)
  keep <- c("Df", "Deviance", "Resid. Df", "Resid. Dev", "Pr(>Chi)")
  keep <- keep[keep %in% names(tab)]
  tab  <- tab[, keep, drop = FALSE]
  
  # Print just the table; return it invisibly for programmatic use
  print(tab, quote = FALSE, digits = digits)
  invisible(tab)
}

extract_or_summary <- function(model, term) {
  or  <- exp(coef(model)[term])
  ci  <- exp(confint(model, parm = term))
  p   <- summary(model)$coefficients[term, "Pr(>|z|)"]
  data.frame(
    Term     = term,
    OR       = round(or, 3),
    CI_lower = round(ci[1], 3),
    CI_upper = round(ci[2], 3),
    p_value  = signif(p, 3),
    row.names = NULL
  )
}

extract_or_summary_auto <- function(model,
                                    terms = NULL, # optionally specify a subset of terms
                                    ci_method = c("profile","wald"),
                                    conf_level = 0.95,
                                    digits = 3,
                                    include_intercept = FALSE) {
  ci_method <- match.arg(ci_method)
  
  # coefficients
  b  <- stats::coef(model)
  nm <- names(b)
  
  # which terms
  if (is.null(terms)) {
    terms <- if (include_intercept) nm else setdiff(nm, "(Intercept)")
  } else {
    terms <- intersect(terms, nm)
  }
  if (length(terms) == 0L) stop("No terms selected. (Did your model only have an intercept?)")
  
  # confidence intervals (profile vs Wald)
  if (ci_method == "profile") {
    ci <- suppressMessages(stats::confint(model, parm = terms, level = conf_level))
  } else {
    ci <- stats::confint.default(model, parm = terms, level = conf_level)
  }
  # If only one term, confint can be a named vector; coerce to 1x2 matrix
  if (is.null(dim(ci))) {
    ci <- matrix(ci, nrow = 1,
                 dimnames = list(terms, c(paste0((1 - conf_level)/2 * 100, " %"),
                                          paste0((1 + conf_level)/2 * 100, " %"))))
  }
  
  # p-values (handle different column names across families)
  sm <- summary(model)$coefficients
  pcol <- grep("^Pr\\(>\\|[zt]\\|\\)$", colnames(sm))
  if (length(pcol) != 1L) stop("Could not find a p-value column in model summary.")
  pvals <- sm[terms, pcol, drop = TRUE]
  
  out <- data.frame(
    Term     = terms,
    OR       = exp(unname(b[terms])),
    CI_lower = exp(ci[, 1]),
    CI_upper = exp(ci[, 2]),
    p_value  = unname(pvals),
    row.names = NULL
  )
  
  # formatting
  out$OR       <- round(out$OR, digits)
  out$CI_lower <- round(out$CI_lower, digits)
  out$CI_upper <- round(out$CI_upper, digits)
  out$p_value  <- signif(out$p_value, 3)
  
  print(out)
}

check_association <- function(df, var1, outcome_var) {
  # print table + Fisher test
  message <- paste("--== Checking association between",var1,"and",outcome_var,"==--")
  cat(message)
  cat("\n---\n")
  l1 <- paste(outcome_var,"outcome")
  tab <- table(df[[outcome_var]], df[[var1]], dnn = c(l1, var1))
  print(tab)
  ft <- fisher.test(tab)
  cat("Fisher p = ", ft$p.value)
  # Wald logistic regression
  cat("\n---\n")
  cat("WALD LOGISTIC REGRESSION\n")
  f <- as.formula(paste(outcome_var, "~", var1))
  model_var1 <- glm(f, data = df, family = binomial)
  extract_or_summary_auto(model_var1)
  # LRT
  cat("\n---\n")
  cat("LRT\n")
  anova_shrink(model_var1, test = "LRT")
  cat("\n---\n")
}

check_association_adjusted <- function(df, var1, outcome_var, adjust_vars = NULL) {
  stopifnot(var1 %in% names(df), outcome_var %in% names(df))
  
  # ---------- Unadjusted: table + Fisher ----------
  cat(sprintf("--== Checking association between %s and %s ==--\n", var1, outcome_var))
  cat("---\n")
  l1 <- paste(outcome_var, "outcome")
  tab <- table(df[[outcome_var]], df[[var1]], dnn = c(l1, var1))
  print(tab)
  ft <- tryCatch(fisher.test(tab), error = function(e) NULL)
  cat("Fisher p =", if (is.null(ft)) "NA (test failed)" else ft$p.value, "\n")
  
  # ---------- Unadjusted: Wald (glm) + LRT ----------
  cat("---\nWALD LOGISTIC REGRESSION (unadjusted)\n")
  f_unadj <- as.formula(paste(outcome_var, "~", var1))
  m_unadj <- tryCatch(suppressWarnings(glm(f_unadj, data = df, family = binomial())),
                      error = function(e) NULL)
  if (!is.null(m_unadj)) {
    if (exists("extract_or_summary_auto")) {
      extract_or_summary_auto(m_unadj)
    } else {
      print(summary(m_unadj))
    }
    cat("\n---\nLRT (unadjusted)\n")
    if (exists("anova_shrink")) {
      anova_shrink(m_unadj, test = "LRT")
    } else {
      print(drop1(m_unadj, test = "LRT"))
    }
  } else {
    cat("Unadjusted glm failed to fit.\n")
  }
  
  # ---------- Adjusted (if requested) ----------
  if (!is.null(adjust_vars) && length(adjust_vars) > 0) {
    missing_adj <- setdiff(adjust_vars, names(df))
    if (length(missing_adj)) {
      warning(sprintf("These adjust_vars are not in df and will be ignored: %s",
                      paste(missing_adj, collapse = ", ")))
      adjust_vars <- setdiff(adjust_vars, missing_adj)
    }
  }
  
  if (!is.null(adjust_vars) && length(adjust_vars) > 0) {
    # Keep only complete cases over outcome, var1, and adjustors
    use_cols <- unique(c(outcome_var, var1, adjust_vars))
    dfa <- df[stats::complete.cases(df[, use_cols, drop = FALSE]), use_cols, drop = FALSE]
    
    cat("\n=== ADJUSTED ANALYSIS ===\n")
    cat("Adjusting for:", paste(adjust_vars, collapse = ", "), "\n")
    cat(sprintf("N (complete cases) = %d\n", nrow(dfa)))
    
    if (nrow(dfa) < 20) {
      cat("Too few complete cases for adjusted model; skipping.\n")
      return(invisible(NULL))
    }
    
    # Build adjusted formula: outcome ~ var1 + adjustors
    rhs <- paste(c(var1, adjust_vars), collapse = " + ")
    f_adj <- as.formula(paste(outcome_var, "~", rhs))
    
    m_adj <- tryCatch(suppressWarnings(glm(f_adj, data = dfa, family = binomial())),
                      error = function(e) NULL)
    if (is.null(m_adj)) {
      cat("Adjusted glm failed to fit.\n")
      return(invisible(NULL))
    }
    
    # Adjusted Wald output
    cat("\nWALD LOGISTIC REGRESSION (adjusted)\n")
    if (exists("extract_or_summary_auto")) {
      extract_or_summary_auto(m_adj)
    } else {
      print(summary(m_adj))
    }
    
    # Adjusted LRT for var1 while keeping adjustors in the model
    cat("\n---\nLRT for", var1, "(adjusted for", paste(adjust_vars, collapse = ", "), ")\n")
    lrt_tab <- tryCatch(drop1(m_adj, scope = var1, test = "LRT"), error = function(e) NULL)
    if (is.null(lrt_tab)) {
      cat("drop1 LRT failed.\n")
    } else {
      print(lrt_tab)
      # If you want just the p-value for var1:
      if (var1 %in% rownames(lrt_tab)) {
        p_lrt <- lrt_tab[var1, "Pr(>Chi)"]
        cat(sprintf("Adjusted LRT p-value for %s: %s\n", var1,
                    ifelse(is.na(p_lrt), "NA", format(signif(p_lrt, 3), digits = 3))))
      }
    }
    cat("---\n")
  }
  
  invisible(NULL)
}

# PREVERI VPLIV HIC (DA/NE) NA IDCI
df <- read.csv("data2.csv")
# Make sure IDCI is binary factor and HIC is coded as 0/1
df$IDCI_fac <- factor(df$IDCI, levels = c(0,1), labels = c("No","Yes"))
df$HIC_fac  <- factor(df$HIC,  levels = c(0,1), labels = c("No","Yes"))
df$hydrocephalus_fac <- factor(df$clinical_hidrocefalus, levels = c(0,1), labels = c("No","Yes"))
# Pretvori subtype_location (NA = No_HIC, 1=HIC1, 2=HIC2, 3=HIC3)
df$HIC_subtype_fac <- factor(ifelse(is.na(df$subtype_location), 0, df$subtype_location),
                             levels = c(0,1,2,3),
                             labels = c("No_HIC","HIC1","HIC2","HIC3"))

# For HIC-patients-only analysis
df_hic <- subset(df, HIC_subtype_fac != "No_HIC")
df_hic$HIC_subtype_fac <- relevel(df_hic$HIC_subtype_fac, ref = "HIC1")

# Univariatna logistična regresija
check_association(df, "HIC_fac", "IDCI_fac")

# Adjusted for hydrocephalus
model_HIC_adj <- glm(IDCI_fac ~ HIC_fac + hydrocephalus_fac, data = df, family = binomial)
res_HIC_adj   <- extract_or_summary(model_HIC_adj, "HIC_facYes")
res_hydro     <- extract_or_summary(model_HIC_adj, "hydrocephalus_facYes")
print(rbind(res_HIC_adj, res_hydro))




# Vpliv HIC klasificiranega glede na volumen (binarno): Meje volumna 5ml, 10ml, 20ml, 50ml
# Create a for loop. For each entry in df that has HIC value 1, check if volume is greater than 5 ml. If it is, add value 1 for HIC5ml for this entry. If it isn't, add 0. If HIC value is 0, then add NA for this entry.
cat("Number of HIC=yes patients:", sum(df$HIC == 1, na.rm=TRUE), "\n")
cat("Number of patients:", sum(!is.na(df$volume)), "\n") 
cat("Mean volume:", mean(df$volume, na.rm=TRUE), "\n")
cat("SD volume:", sd(df$volume, na.rm=TRUE), "\n")
cat("Min volume:", min(df$volume, na.rm=TRUE), "\n")
cat("Max volume:", max(df$volume, na.rm=TRUE), "\n")
library(ggplot2)
# Histogram
ggplot(df, aes(x = volume)) +
  geom_histogram(bins = 30, fill = "steelblue", alpha = 0.7, na.rm = TRUE) +
  geom_vline(aes(xintercept = mean(volume, na.rm = TRUE)),
             color = "darkgreen", linetype = "dashed", size = 0.7) +
  theme_minimal() +
  labs(title = "Distribution of HIC volume",
       x = "Volume (ml)", y = "Count")
# Boxplot
ggplot(df, aes(x = "", y = volume)) +
  geom_boxplot(fill = "skyblue", alpha = 0.7, na.rm = TRUE) +
  geom_jitter(width = 0.05, alpha = 0.3, na.rm = TRUE) +
  theme_minimal() +
  labs(title = "Boxplot of HIC volume",
       x = "", 
       y = "Volume (ml)")
# Now create a boxplot as above. I want you to label the patients who have IDCI (IDCI=1) as red.
ggplot(df, aes(x = "", y = volume)) +
  geom_boxplot(fill = "skyblue", alpha = 0.7, na.rm = TRUE) +
  geom_jitter(aes(color = IDCI_fac), width = 0.2, alpha = 0.6, na.rm = TRUE) +
  scale_color_manual(values = c("No" = "black", "Yes" = "red"), name = "IDCI") +
  theme_minimal() +
  labs(title = "Boxplot of HIC volume (IDCI highlighted)",
       x = "", 
       y = "Volume (ml)")

# a) izločeni ne-HIC pacienti
df$HIC5ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 5, 1L, 0L), NA_integer_))
df$HIC5ml_fac <- factor(df$HIC5ml, levels = c(0,1), labels = c("<5 ml", "≥5 ml"))
#HIC z mejo 10ml
df$HIC10ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 10, 1L, 0L), NA_integer_))
df$HIC10ml_fac <- factor(df$HIC10ml, levels = c(0,1), labels = c("<10 ml", "≥10 ml"))
#HIC z mejo 20ml
df$HIC20ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 20, 1L, 0L), NA_integer_))
df$HIC20ml_fac <- factor(df$HIC20ml, levels = c(0,1), labels = c("<20 ml", "≥20 ml"))
#HIC z mejo 50ml
df$HIC50ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 50, 1L, 0L), NA_integer_))
df$HIC50ml_fac <- factor(df$HIC50ml, levels = c(0,1), labels = c("<50 ml", "≥50 ml"))

check_association(df, "HIC5ml_fac", "IDCI_fac")
# p = 0.0183
check_association(df, "HIC10ml_fac", "IDCI_fac")
# p = 0.102
check_association(df, "HIC20ml_fac", "IDCI_fac")
# p = 0.452
check_association(df, "HIC50ml_fac", "IDCI_fac")
# p = 0.113

# b) vsi pacienti (pacienti HIC=no vključeni)
df$HIC5ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 5, 1L, 0L), 0L))
df$HIC5ml_fac <- factor(df$HIC5ml, levels = c(0,1), labels = c("<5 ml", "≥5 ml"))
df$HIC10ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 10, 1L, 0L), 0L))
df$HIC10ml_fac <- factor(df$HIC10ml, levels = c(0,1), labels = c("<10 ml", "≥10 ml"))
df$HIC20ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 20, 1L, 0L), 0L))
df$HIC20ml_fac <- factor(df$HIC20ml, levels = c(0,1), labels = c("<20 ml", "≥20 ml"))
df$HIC50ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 50, 1L, 0L), 0L))
df$HIC50ml_fac <- factor(df$HIC50ml, levels = c(0,1), labels = c("<50 ml", "≥50 ml"))

check_association(df, "HIC5ml_fac", "IDCI_fac")
# p = 0.913
check_association(df, "HIC10ml_fac", "IDCI_fac")
# p = 0.868
check_association(df, "HIC20ml_fac", "IDCI_fac")
# p = 0.816
check_association(df, "HIC50ml_fac", "IDCI_fac")
# p = 0.969

# a2) adjusted for cisternal_SAH
df$HIC5ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 5, 1L, 0L), NA_integer_))
df$HIC5ml_fac <- factor(df$HIC5ml, levels = c(0,1), labels = c("<5 ml", "≥5 ml"))
df$HIC10ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 10, 1L, 0L), NA_integer_))
df$HIC10ml_fac <- factor(df$HIC10ml, levels = c(0,1), labels = c("<10 ml", "≥10 ml"))
df$HIC20ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 20, 1L, 0L), NA_integer_))
df$HIC20ml_fac <- factor(df$HIC20ml, levels = c(0,1), labels = c("<20 ml", "≥20 ml"))
df$HIC50ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 50, 1L, 0L), NA_integer_))
df$HIC50ml_fac <- factor(df$HIC50ml, levels = c(0,1), labels = c("<50 ml", "≥50 ml"))

check_association_adjusted(df, "HIC5ml_fac", "IDCI_fac", adjust_vars = c("cisternal_SAH"))
# p = 0.0156
check_association_adjusted(df, "HIC10ml_fac", "IDCI_fac", adjust_vars = c("cisternal_SAH"))
check_association_adjusted(df, "HIC20ml_fac", "IDCI_fac", adjust_vars = c("cisternal_SAH"))
check_association_adjusted(df, "HIC50ml_fac", "IDCI_fac", adjust_vars = c("cisternal_SAH"))

# b2) adjusted for cisternal_SAH
df$HIC5ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 5, 1L, 0L), 0L))
df$HIC5ml_fac <- factor(df$HIC5ml, levels = c(0,1), labels = c("<5 ml", "≥5 ml"))
df$HIC10ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 10, 1L, 0L), 0L))
df$HIC10ml_fac <- factor(df$HIC10ml, levels = c(0,1), labels = c("<10 ml", "≥10 ml"))
df$HIC20ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 20, 1L, 0L), 0L))
df$HIC20ml_fac <- factor(df$HIC20ml, levels = c(0,1), labels = c("<20 ml", "≥20 ml"))
df$HIC50ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 50, 1L, 0L), 0L))
df$HIC50ml_fac <- factor(df$HIC50ml, levels = c(0,1), labels = c("<50 ml", "≥50 ml"))

check_association_adjusted(df, "HIC5ml_fac", "IDCI_fac", adjust_vars = c("cisternal_SAH"))
check_association_adjusted(df, "HIC10ml_fac", "IDCI_fac", adjust_vars = c("cisternal_SAH"))
check_association_adjusted(df, "HIC20ml_fac", "IDCI_fac", adjust_vars = c("cisternal_SAH"))
check_association_adjusted(df, "HIC50ml_fac", "IDCI_fac", adjust_vars = c("cisternal_SAH"))


# VPLIV VOLUMNA HIC NA IDCI (ZVEZNO)
# Preveri zvezen vpliv vplumna HIC na IDCI. Ali lahko večji HIC napove IDCI?
model_vol <- glm(IDCI_fac ~ volume, data = df, family = binomial)
extract_or_summary_auto(model_vol)

# Now I want you to compute the volume of HIC at which the volume becomes a statistically significant predictor
library(pROC)
roc_obj <- roc(df$IDCI_fac, df$volume, ci=TRUE, na.rm=TRUE)
plot(roc_obj, print.thres = "best", print.thres.best.method = "youden")
coords(roc_obj, "best", ret = c("threshold", "sensitivity", "specificity"))
#   threshold sensitivity specificity
#         3.8         0.5   0.8404255
# Using ROC curve analysis, a threshold HIC volume of 3.8 ml was identified as the optimal cut-off for predicting IDCI, yielding a sensitivity of 50% and a specificity of 84.0%.
df$HIC3p8ml_fac <- with(df, ifelse(HIC == 1, ifelse(volume >= 3.8, 1L, 0L), NA_integer_))
check_association(df, "HIC3p8ml_fac", "IDCI_fac")


# VPLIV SUBTIPA HIC NA IDCI
# Univariatna analiza na celi kohorti
check_association(df, "HIC_subtype_fac", "IDCI_fac")
# Univariatna analiza samo na pacientih s HIC
check_association(df_hic, "HIC_subtype_fac", "IDCI_fac")
# HIC2 vs HIC1: not significant (p = 0.451)
# HIC3 vs HIC1: not significant (p = 0.886)
# check association between HIC1 against HIC2+3 
df_hic$HIC1_vs_23 <- ifelse(df_hic$HIC_subtype_fac == "HIC1", "HIC1", "HIC2+3")
df_hic$HIC1_vs_23 <- factor(df_hic$HIC1_vs_23, levels = c("HIC1","HIC2+3"))
check_association(df_hic, "HIC1_vs_23", "IDCI_fac")
# p = 0.623
# check association HIC2+3 vs No_HIC
df$HIC23_vs_NoHIC <- ifelse(df$HIC == 0, "No_HIC",
                            ifelse(df$HIC_subtype_fac %in% c("HIC2","HIC3"), "HIC2+3", NA))
df$HIC23_vs_NoHIC <- factor(df$HIC23_vs_NoHIC, levels = c("No_HIC","HIC2+3"))
check_association(df, "HIC23_vs_NoHIC", "IDCI_fac")

# Adjusted associations for SAH
check_association_adjusted(df, "HIC_subtype_fac", "IDCI_fac", adjust_vars = c("cisternal_SAH"))
check_association_adjusted(df, "HIC23_vs_NoHIC", "IDCI_fac", adjust_vars = c("cisternal_SAH"))
check_association_adjusted(df_hic, "HIC_subtype_fac", "IDCI_fac", adjust_vars = c("cisternal_SAH"))

# Do a box plot of HIC-patients only, and mark all IDCI patients with a cross, others with a dot.
# Use dark green color for HIC_subtype 1, dark blue for 2, and dark red for 3.
ggplot(df_hic, aes(x = HIC_subtype_fac, y = volume, fill = HIC_subtype_fac)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.3, color = "black") +
  geom_point(aes(shape = IDCI_fac, color = HIC_subtype_fac),
             position = position_jitter(width = 0.2, height = 0)) +
  scale_shape_manual(values = c("No" = 16, "Yes" = 4)) +  # dot = 16, cross = 4
  scale_fill_manual(values = c("HIC1" = "darkgreen",
                               "HIC2" = "darkblue",
                               "HIC3" = "darkred")) +
  scale_color_manual(values = c("HIC1" = "darkgreen",
                                "HIC2" = "darkblue",
                                "HIC3" = "darkred")) +
  labs(x = "HIC subtype", y = "HIC volume (ml)", 
       shape = "IDCI status") +
  theme_minimal(base_size = 14)


ggplot(df_hic, aes(x = "All_HIC", y = volume)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.3, color = "black", fill = "gray80") +
  geom_point(
    aes(
      x = ifelse(HIC_subtype_fac == "HIC1", 0.85,
                 ifelse(HIC_subtype_fac == "HIC2", 1.00, 1.15)),  # offset subtypes
      color = HIC_subtype_fac,
      shape = IDCI_fac
    ),
    position = position_jitter(width = 0.05, height = 0)   # keep small jitter
  ) +
  scale_color_manual(values = c("HIC1" = "darkgreen",
                                "HIC2" = "darkblue",
                                "HIC3" = "darkred")) +
  scale_shape_manual(values = c("No" = 16, "Yes" = 4)) +
  labs(x = "HIC patients (all subtypes pooled)", 
       y = "HIC volume (ml)",
       color = "HIC subtype",
       shape = "IDCI status") +
  theme_minimal(base_size = 14)
```

HIC analysis code output
```
> # PREVERI VPLIV HIC (DA/NE) NA IDCI
> df <- read.csv("data2.csv")
> # Make sure IDCI is binary factor and HIC is coded as 0/1
> df$IDCI_fac <- factor(df$IDCI, levels = c(0,1), labels = c("No","Yes"))
> df$HIC_fac  <- factor(df$HIC,  levels = c(0,1), labels = c("No","Yes"))
> df$hydrocephalus_fac <- factor(df$clinical_hidrocefalus, levels = c(0,1), labels = c("No","Yes"))
> # Pretvori subtype_location (NA = No_HIC, 1=HIC1, 2=HIC2, 3=HIC3)
> df$HIC_subtype_fac <- factor(ifelse(is.na(df$subtype_location), 0, df$subtype_location),
+                              levels = c(0,1,2,3),
+                              labels = c("No_HIC","HIC1","HIC2","HIC3"))
> # For HIC-patients-only analysis
> df_hic <- subset(df, HIC_subtype_fac != "No_HIC")
> df_hic$HIC_subtype_fac <- relevel(df_hic$HIC_subtype_fac, ref = "HIC1")
> # Univariatna logistična regresija
> check_association(df, "HIC_fac", "IDCI_fac")
--== Checking association between HIC_fac and IDCI_fac ==--
---
                HIC_fac
IDCI_fac outcome  No Yes
             No  331  95
             Yes  46  22
Fisher p =  0.09001415
---
WALD LOGISTIC REGRESSION
        Term    OR CI_lower CI_upper p_value
1 HIC_facYes 1.666    0.941    2.881  0.0723

---
LRT
        Df Deviance Resid. Df Resid. Dev   Pr(>Chi)
NULL    NA       NA       493   395.8697         NA
HIC_fac  1 3.087998       492   392.7817 0.07887178

---
> # Adjusted for hydrocephalus
> model_HIC_adj <- glm(IDCI_fac ~ HIC_fac + hydrocephalus_fac, data = df, family = binomial)
> res_HIC_adj   <- extract_or_summary(model_HIC_adj, "HIC_facYes")
Waiting for profiling to be done...
> res_hydro     <- extract_or_summary(model_HIC_adj, "hydrocephalus_facYes")
Waiting for profiling to be done...
> print(rbind(res_HIC_adj, res_hydro))
                  Term    OR CI_lower CI_upper  p_value
1           HIC_facYes 1.379    0.745    2.482 0.293000
2 hydrocephalus_facYes 2.724    1.581    4.746 0.000335
> # Vpliv HIC klasificiranega glede na volumen (binarno): Meje volumna 5ml, 10ml, 20ml, 50ml
> # Create a for loop. For each entry in df that has HIC value 1, check if volume is greater than 5 ml. If it is, add value 1 for HIC5ml for this entry. If it isn't, add 0. If HIC value is 0, then add NA for this entry.
> cat("Number of HIC=yes patients:", sum(df$HIC == 1, na.rm=TRUE), "\n")
Number of HIC=yes patients: 119 
> cat("Number of patients:", sum(!is.na(df$volume)), "\n") 
Number of patients: 118 
> cat("Mean volume:", mean(df$volume, na.rm=TRUE), "\n")
Mean volume: 16.67797 
> cat("SD volume:", sd(df$volume, na.rm=TRUE), "\n")
SD volume: 18.58021 
> cat("Min volume:", min(df$volume, na.rm=TRUE), "\n")
Min volume: 0.5 
> cat("Max volume:", max(df$volume, na.rm=TRUE), "\n")
Max volume: 96.3 
> library(ggplot2)
> # Histogram
> ggplot(df, aes(x = volume)) +
+   geom_histogram(bins = 30, fill = "steelblue", alpha = 0.7, na.rm = TRUE) +
+   geom_vline(aes(xintercept = mean(volume, na.rm = TRUE)),
+              color = "darkgreen", linetype = "dashed", size = 0.7) +
+   theme_minimal() +
+   labs(title = "Distribution of HIC volume",
+        x = "Volume (ml)", y = "Count")
Warning message:
Using `size` aesthetic for lines was deprecated in ggplot2 3.4.0.
ℹ Please use `linewidth` instead.
This warning is displayed once every 8 hours.
Call `lifecycle::last_lifecycle_warnings()` to see where this warning was generated. 
> # Boxplot
> ggplot(df, aes(x = "", y = volume)) +
+   geom_boxplot(fill = "skyblue", alpha = 0.7, na.rm = TRUE) +
+   geom_jitter(width = 0.05, alpha = 0.3, na.rm = TRUE) +
+   theme_minimal() +
+   labs(title = "Boxplot of HIC volume",
+        x = "", 
+        y = "Volume (ml)")
> # Now create a boxplot as above. I want you to label the patients who have IDCI (IDCI=1) as red.
> ggplot(df, aes(x = "", y = volume)) +
+   geom_boxplot(fill = "skyblue", alpha = 0.7, na.rm = TRUE) +
+   geom_jitter(aes(color = IDCI_fac), width = 0.2, alpha = 0.6, na.rm = TRUE) +
+   scale_color_manual(values = c("No" = "black", "Yes" = "red"), name = "IDCI") +
+   theme_minimal() +
+   labs(title = "Boxplot of HIC volume (IDCI highlighted)",
+        x = "", 
+        y = "Volume (ml)")
> # a) izločeni ne-HIC pacienti
> df$HIC5ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 5, 1L, 0L), NA_integer_))
> df$HIC5ml_fac <- factor(df$HIC5ml, levels = c(0,1), labels = c("<5 ml", "≥5 ml"))
> #HIC z mejo 10ml
> df$HIC10ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 10, 1L, 0L), NA_integer_))
> df$HIC10ml_fac <- factor(df$HIC10ml, levels = c(0,1), labels = c("<10 ml", "≥10 ml"))
> #HIC z mejo 20ml
> df$HIC20ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 20, 1L, 0L), NA_integer_))
> df$HIC20ml_fac <- factor(df$HIC20ml, levels = c(0,1), labels = c("<20 ml", "≥20 ml"))
> #HIC z mejo 50ml
> df$HIC50ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 50, 1L, 0L), NA_integer_))
> df$HIC50ml_fac <- factor(df$HIC50ml, levels = c(0,1), labels = c("<50 ml", "≥50 ml"))
> check_association(df, "HIC5ml_fac", "IDCI_fac")
--== Checking association between HIC5ml_fac and IDCI_fac ==--
---
                HIC5ml_fac
IDCI_fac outcome <5 ml ≥5 ml
             No     22    72
             Yes    11    11
Fisher p =  0.01833964
---
WALD LOGISTIC REGRESSION
             Term    OR CI_lower CI_upper p_value
1 HIC5ml_fac≥5 ml 0.306    0.115    0.803  0.0158

---
LRT
           Df Deviance Resid. Df Resid. Dev   Pr(>Chi)
NULL       NA       NA       115   112.6876         NA
HIC5ml_fac  1 5.743778       114   106.9439 0.01654716

---
> # p = 0.0183
> check_association(df, "HIC10ml_fac", "IDCI_fac")
--== Checking association between HIC10ml_fac and IDCI_fac ==--
---
                HIC10ml_fac
IDCI_fac outcome <10 ml ≥10 ml
             No      41     53
             Yes     14      8
Fisher p =  0.1024345
---
WALD LOGISTIC REGRESSION
               Term    OR CI_lower CI_upper p_value
1 HIC10ml_fac≥10 ml 0.442    0.163    1.133  0.0954

---
LRT
            Df Deviance Resid. Df Resid. Dev   Pr(>Chi)
NULL        NA       NA       115   112.6876         NA
HIC10ml_fac  1 2.882898       114   109.8047 0.08952479

---
> # p = 0.102
> check_association(df, "HIC20ml_fac", "IDCI_fac")
--== Checking association between HIC20ml_fac and IDCI_fac ==--
---
                HIC20ml_fac
IDCI_fac outcome <20 ml ≥20 ml
             No      66     28
             Yes     17      5
Fisher p =  0.6065133
---
WALD LOGISTIC REGRESSION
               Term    OR CI_lower CI_upper p_value
1 HIC20ml_fac≥20 ml 0.693    0.211    1.952    0.51

---
LRT
            Df  Deviance Resid. Df Resid. Dev  Pr(>Chi)
NULL        NA        NA       115   112.6876        NA
HIC20ml_fac  1 0.4521087       114   112.2355 0.5013353

---
> # p = 0.452
> check_association(df, "HIC50ml_fac", "IDCI_fac")
--== Checking association between HIC50ml_fac and IDCI_fac ==--
---
                HIC50ml_fac
IDCI_fac outcome <50 ml ≥50 ml
             No      88      6
             Yes     21      1
Fisher p =  1
---
WALD LOGISTIC REGRESSION
               Term    OR CI_lower CI_upper p_value
1 HIC50ml_fac≥50 ml 0.698    0.036    4.397   0.746

---
LRT
            Df  Deviance Resid. Df Resid. Dev  Pr(>Chi)
NULL        NA        NA       115   112.6876        NA
HIC50ml_fac  1 0.1133923       114   112.5742 0.7363146

---
> # b) vsi pacienti (pacienti HIC=no vključeni)
> df$HIC5ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 5, 1L, 0L), 0L))
> df$HIC5ml_fac <- factor(df$HIC5ml, levels = c(0,1), labels = c("<5 ml", "≥5 ml"))
> df$HIC10ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 10, 1L, 0L), 0L))
> df$HIC10ml_fac <- factor(df$HIC10ml, levels = c(0,1), labels = c("<10 ml", "≥10 ml"))
> df$HIC20ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 20, 1L, 0L), 0L))
> df$HIC20ml_fac <- factor(df$HIC20ml, levels = c(0,1), labels = c("<20 ml", "≥20 ml"))
> df$HIC50ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 50, 1L, 0L), 0L))
> df$HIC50ml_fac <- factor(df$HIC50ml, levels = c(0,1), labels = c("<50 ml", "≥50 ml"))
> check_association(df, "HIC5ml_fac", "IDCI_fac")
--== Checking association between HIC5ml_fac and IDCI_fac ==--
---
                HIC5ml_fac
IDCI_fac outcome <5 ml ≥5 ml
             No    353    72
             Yes    57    11
Fisher p =  1
---
WALD LOGISTIC REGRESSION
             Term    OR CI_lower CI_upper p_value
1 HIC5ml_fac≥5 ml 0.946    0.451    1.829   0.876

---
LRT
           Df   Deviance Resid. Df Resid. Dev  Pr(>Chi)
NULL       NA         NA       492   395.5732        NA
HIC5ml_fac  1 0.02470214       491   395.5485 0.8751116

---
> # p = 0.913
> check_association(df, "HIC10ml_fac", "IDCI_fac")
--== Checking association between HIC10ml_fac and IDCI_fac ==--
---
                HIC10ml_fac
IDCI_fac outcome <10 ml ≥10 ml
             No     372     53
             Yes     60      8
Fisher p =  1
---
WALD LOGISTIC REGRESSION
               Term    OR CI_lower CI_upper p_value
1 HIC10ml_fac≥10 ml 0.936    0.395    1.965    0.87

---
LRT
            Df   Deviance Resid. Df Resid. Dev  Pr(>Chi)
NULL        NA         NA       492   395.5732        NA
HIC10ml_fac  1 0.02726699       491   395.5459 0.8688439

---
> # p = 0.868
> check_association(df, "HIC20ml_fac", "IDCI_fac")
--== Checking association between HIC20ml_fac and IDCI_fac ==--
---
                HIC20ml_fac
IDCI_fac outcome <20 ml ≥20 ml
             No     397     28
             Yes     63      5
Fisher p =  0.7941604
---
WALD LOGISTIC REGRESSION
               Term    OR CI_lower CI_upper p_value
1 HIC20ml_fac≥20 ml 1.125    0.372    2.793   0.815

---
LRT
            Df   Deviance Resid. Df Resid. Dev  Pr(>Chi)
NULL        NA         NA       492   395.5732        NA
HIC20ml_fac  1 0.05354882       491   395.5197 0.8169993

---
> # p = 0.816
> check_association(df, "HIC50ml_fac", "IDCI_fac")
--== Checking association between HIC50ml_fac and IDCI_fac ==--
---
                HIC50ml_fac
IDCI_fac outcome <50 ml ≥50 ml
             No     419      6
             Yes     67      1
Fisher p =  1
---
WALD LOGISTIC REGRESSION
               Term    OR CI_lower CI_upper p_value
1 HIC50ml_fac≥50 ml 1.042    0.055    6.233    0.97

---
LRT
            Df    Deviance Resid. Df Resid. Dev Pr(>Chi)
NULL        NA          NA       492   395.5732       NA
HIC50ml_fac  1 0.001435122       491   395.5718 0.969781

---
> # a2) adjusted for cisternal_SAH
> df$HIC5ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 5, 1L, 0L), NA_integer_))
> df$HIC5ml_fac <- factor(df$HIC5ml, levels = c(0,1), labels = c("<5 ml", "≥5 ml"))
> df$HIC10ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 10, 1L, 0L), NA_integer_))
> df$HIC10ml_fac <- factor(df$HIC10ml, levels = c(0,1), labels = c("<10 ml", "≥10 ml"))
> df$HIC20ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 20, 1L, 0L), NA_integer_))
> df$HIC20ml_fac <- factor(df$HIC20ml, levels = c(0,1), labels = c("<20 ml", "≥20 ml"))
> df$HIC50ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 50, 1L, 0L), NA_integer_))
> df$HIC50ml_fac <- factor(df$HIC50ml, levels = c(0,1), labels = c("<50 ml", "≥50 ml"))
> check_association_adjusted(df, "HIC5ml_fac", "IDCI_fac", adjust_vars = c("cisternal_SAH"))
--== Checking association between HIC5ml_fac and IDCI_fac ==--
---
                HIC5ml_fac
IDCI_fac outcome <5 ml ≥5 ml
             No     22    72
             Yes    11    11
Fisher p = 0.01833964 
---
WALD LOGISTIC REGRESSION (unadjusted)
             Term    OR CI_lower CI_upper p_value
1 HIC5ml_fac≥5 ml 0.306    0.115    0.803  0.0158

---
LRT (unadjusted)
           Df Deviance Resid. Df Resid. Dev   Pr(>Chi)
NULL       NA       NA       115   112.6876         NA
HIC5ml_fac  1 5.743778       114   106.9439 0.01654716

=== ADJUSTED ANALYSIS ===
Adjusting for: cisternal_SAH 
N (complete cases) = 116

WALD LOGISTIC REGRESSION (adjusted)
             Term    OR CI_lower CI_upper p_value
1 HIC5ml_fac≥5 ml 0.301    0.113    0.794  0.0149
2   cisternal_SAH 1.321    0.517    3.713  0.5740

---
LRT for HIC5ml_fac (adjusted for cisternal_SAH )
Single term deletions

Model:
IDCI_fac ~ HIC5ml_fac + cisternal_SAH
           Df Deviance    AIC    LRT Pr(>Chi)  
<none>          106.62 112.62                  
HIC5ml_fac  1   112.47 116.47 5.8529  0.01555 *
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
Adjusted LRT p-value for HIC5ml_fac: 0.0156
---
> # p = 0.0156
> check_association_adjusted(df, "HIC10ml_fac", "IDCI_fac", adjust_vars = c("cisternal_SAH"))
--== Checking association between HIC10ml_fac and IDCI_fac ==--
---
                HIC10ml_fac
IDCI_fac outcome <10 ml ≥10 ml
             No      41     53
             Yes     14      8
Fisher p = 0.1024345 
---
WALD LOGISTIC REGRESSION (unadjusted)
               Term    OR CI_lower CI_upper p_value
1 HIC10ml_fac≥10 ml 0.442    0.163    1.133  0.0954

---
LRT (unadjusted)
            Df Deviance Resid. Df Resid. Dev   Pr(>Chi)
NULL        NA       NA       115   112.6876         NA
HIC10ml_fac  1 2.882898       114   109.8047 0.08952479

=== ADJUSTED ANALYSIS ===
Adjusting for: cisternal_SAH 
N (complete cases) = 116

WALD LOGISTIC REGRESSION (adjusted)
               Term    OR CI_lower CI_upper p_value
1 HIC10ml_fac≥10 ml 0.448    0.164    1.154   0.103
2     cisternal_SAH 1.155    0.454    3.217   0.770

---
LRT for HIC10ml_fac (adjusted for cisternal_SAH )
Single term deletions

Model:
IDCI_fac ~ HIC10ml_fac + cisternal_SAH
            Df Deviance    AIC    LRT Pr(>Chi)  
<none>           109.72 115.72                  
HIC10ml_fac  1   112.47 116.47 2.7548  0.09696 .
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
Adjusted LRT p-value for HIC10ml_fac: 0.097
---
> check_association_adjusted(df, "HIC20ml_fac", "IDCI_fac", adjust_vars = c("cisternal_SAH"))
--== Checking association between HIC20ml_fac and IDCI_fac ==--
---
                HIC20ml_fac
IDCI_fac outcome <20 ml ≥20 ml
             No      66     28
             Yes     17      5
Fisher p = 0.6065133 
---
WALD LOGISTIC REGRESSION (unadjusted)
               Term    OR CI_lower CI_upper p_value
1 HIC20ml_fac≥20 ml 0.693    0.211    1.952    0.51

---
LRT (unadjusted)
            Df  Deviance Resid. Df Resid. Dev  Pr(>Chi)
NULL        NA        NA       115   112.6876        NA
HIC20ml_fac  1 0.4521087       114   112.2355 0.5013353

=== ADJUSTED ANALYSIS ===
Adjusting for: cisternal_SAH 
N (complete cases) = 116

WALD LOGISTIC REGRESSION (adjusted)
               Term    OR CI_lower CI_upper p_value
1 HIC20ml_fac≥20 ml 0.705    0.214    1.994   0.531
2     cisternal_SAH 1.222    0.483    3.400   0.683

---
LRT for HIC20ml_fac (adjusted for cisternal_SAH )
Single term deletions

Model:
IDCI_fac ~ HIC20ml_fac + cisternal_SAH
            Df Deviance    AIC     LRT Pr(>Chi)
<none>           112.06 118.06                 
HIC20ml_fac  1   112.47 116.47 0.40747   0.5233
Adjusted LRT p-value for HIC20ml_fac: 0.523
---
> check_association_adjusted(df, "HIC50ml_fac", "IDCI_fac", adjust_vars = c("cisternal_SAH"))
--== Checking association between HIC50ml_fac and IDCI_fac ==--
---
                HIC50ml_fac
IDCI_fac outcome <50 ml ≥50 ml
             No      88      6
             Yes     21      1
Fisher p = 1 
---
WALD LOGISTIC REGRESSION (unadjusted)
               Term    OR CI_lower CI_upper p_value
1 HIC50ml_fac≥50 ml 0.698    0.036    4.397   0.746

---
LRT (unadjusted)
            Df  Deviance Resid. Df Resid. Dev  Pr(>Chi)
NULL        NA        NA       115   112.6876        NA
HIC50ml_fac  1 0.1133923       114   112.5742 0.7363146

=== ADJUSTED ANALYSIS ===
Adjusting for: cisternal_SAH 
N (complete cases) = 116

WALD LOGISTIC REGRESSION (adjusted)
               Term    OR CI_lower CI_upper p_value
1 HIC50ml_fac≥50 ml 0.709    0.036    4.482   0.756
2     cisternal_SAH 1.246    0.493    3.462   0.654

---
LRT for HIC50ml_fac (adjusted for cisternal_SAH )
Single term deletions

Model:
IDCI_fac ~ HIC50ml_fac + cisternal_SAH
            Df Deviance    AIC     LRT Pr(>Chi)
<none>           112.37 118.37                 
HIC50ml_fac  1   112.47 116.47 0.10351   0.7477
Adjusted LRT p-value for HIC50ml_fac: 0.748
---
> # b2) adjusted for cisternal_SAH
> df$HIC5ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 5, 1L, 0L), 0L))
> df$HIC5ml_fac <- factor(df$HIC5ml, levels = c(0,1), labels = c("<5 ml", "≥5 ml"))
> df$HIC10ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 10, 1L, 0L), 0L))
> df$HIC10ml_fac <- factor(df$HIC10ml, levels = c(0,1), labels = c("<10 ml", "≥10 ml"))
> df$HIC20ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 20, 1L, 0L), 0L))
> df$HIC20ml_fac <- factor(df$HIC20ml, levels = c(0,1), labels = c("<20 ml", "≥20 ml"))
> df$HIC50ml <- with(df, ifelse(HIC == 1, ifelse(volume >= 50, 1L, 0L), 0L))
> df$HIC50ml_fac <- factor(df$HIC50ml, levels = c(0,1), labels = c("<50 ml", "≥50 ml"))
> check_association_adjusted(df, "HIC5ml_fac", "IDCI_fac", adjust_vars = c("cisternal_SAH"))
--== Checking association between HIC5ml_fac and IDCI_fac ==--
---
                HIC5ml_fac
IDCI_fac outcome <5 ml ≥5 ml
             No    353    72
             Yes    57    11
Fisher p = 1 
---
WALD LOGISTIC REGRESSION (unadjusted)
             Term    OR CI_lower CI_upper p_value
1 HIC5ml_fac≥5 ml 0.946    0.451    1.829   0.876

---
LRT (unadjusted)
           Df   Deviance Resid. Df Resid. Dev  Pr(>Chi)
NULL       NA         NA       492   395.5732        NA
HIC5ml_fac  1 0.02470214       491   395.5485 0.8751116

=== ADJUSTED ANALYSIS ===
Adjusting for: cisternal_SAH 
N (complete cases) = 493

WALD LOGISTIC REGRESSION (adjusted)
             Term    OR CI_lower CI_upper  p_value
1 HIC5ml_fac≥5 ml 0.862    0.408    1.682 0.679000
2   cisternal_SAH 2.749    1.612    5.033 0.000458

---
LRT for HIC5ml_fac (adjusted for cisternal_SAH )
Single term deletions

Model:
IDCI_fac ~ HIC5ml_fac + cisternal_SAH
           Df Deviance    AIC     LRT Pr(>Chi)
<none>          380.35 386.35                 
HIC5ml_fac  1   380.53 384.53 0.17526   0.6755
Adjusted LRT p-value for HIC5ml_fac: 0.675
---
> check_association_adjusted(df, "HIC10ml_fac", "IDCI_fac", adjust_vars = c("cisternal_SAH"))
--== Checking association between HIC10ml_fac and IDCI_fac ==--
---
                HIC10ml_fac
IDCI_fac outcome <10 ml ≥10 ml
             No     372     53
             Yes     60      8
Fisher p = 1 
---
WALD LOGISTIC REGRESSION (unadjusted)
               Term    OR CI_lower CI_upper p_value
1 HIC10ml_fac≥10 ml 0.936    0.395    1.965    0.87

---
LRT (unadjusted)
            Df   Deviance Resid. Df Resid. Dev  Pr(>Chi)
NULL        NA         NA       492   395.5732        NA
HIC10ml_fac  1 0.02726699       491   395.5459 0.8688439

=== ADJUSTED ANALYSIS ===
Adjusting for: cisternal_SAH 
N (complete cases) = 493

WALD LOGISTIC REGRESSION (adjusted)
               Term    OR CI_lower CI_upper  p_value
1 HIC10ml_fac≥10 ml 0.912    0.382    1.936 0.822000
2     cisternal_SAH 2.734    1.604    5.004 0.000486

---
LRT for HIC10ml_fac (adjusted for cisternal_SAH )
Single term deletions

Model:
IDCI_fac ~ HIC10ml_fac + cisternal_SAH
            Df Deviance    AIC      LRT Pr(>Chi)
<none>           380.48 386.48                  
HIC10ml_fac  1   380.53 384.53 0.051564   0.8204
Adjusted LRT p-value for HIC10ml_fac: 0.82
---
> check_association_adjusted(df, "HIC20ml_fac", "IDCI_fac", adjust_vars = c("cisternal_SAH"))
--== Checking association between HIC20ml_fac and IDCI_fac ==--
---
                HIC20ml_fac
IDCI_fac outcome <20 ml ≥20 ml
             No     397     28
             Yes     63      5
Fisher p = 0.7941604 
---
WALD LOGISTIC REGRESSION (unadjusted)
               Term    OR CI_lower CI_upper p_value
1 HIC20ml_fac≥20 ml 1.125    0.372    2.793   0.815

---
LRT (unadjusted)
            Df   Deviance Resid. Df Resid. Dev  Pr(>Chi)
NULL        NA         NA       492   395.5732        NA
HIC20ml_fac  1 0.05354882       491   395.5197 0.8169993

=== ADJUSTED ANALYSIS ===
Adjusting for: cisternal_SAH 
N (complete cases) = 493

WALD LOGISTIC REGRESSION (adjusted)
               Term    OR CI_lower CI_upper  p_value
1 HIC20ml_fac≥20 ml 1.119    0.366    2.823 0.825000
2     cisternal_SAH 2.736    1.604    5.010 0.000491

---
LRT for HIC20ml_fac (adjusted for cisternal_SAH )
Single term deletions

Model:
IDCI_fac ~ HIC20ml_fac + cisternal_SAH
            Df Deviance    AIC      LRT Pr(>Chi)
<none>           380.48 386.48                  
HIC20ml_fac  1   380.53 384.53 0.047606   0.8273
Adjusted LRT p-value for HIC20ml_fac: 0.827
---
> check_association_adjusted(df, "HIC50ml_fac", "IDCI_fac", adjust_vars = c("cisternal_SAH"))
--== Checking association between HIC50ml_fac and IDCI_fac ==--
---
                HIC50ml_fac
IDCI_fac outcome <50 ml ≥50 ml
             No     419      6
             Yes     67      1
Fisher p = 1 
---
WALD LOGISTIC REGRESSION (unadjusted)
               Term    OR CI_lower CI_upper p_value
1 HIC50ml_fac≥50 ml 1.042    0.055    6.233    0.97

---
LRT (unadjusted)
            Df    Deviance Resid. Df Resid. Dev Pr(>Chi)
NULL        NA          NA       492   395.5732       NA
HIC50ml_fac  1 0.001435122       491   395.5718 0.969781

=== ADJUSTED ANALYSIS ===
Adjusting for: cisternal_SAH 
N (complete cases) = 493

WALD LOGISTIC REGRESSION (adjusted)
               Term    OR CI_lower CI_upper  p_value
1 HIC50ml_fac≥50 ml 1.039    0.054    6.466 0.972000
2     cisternal_SAH 2.735    1.604    5.006 0.000491

---
LRT for HIC50ml_fac (adjusted for cisternal_SAH )
Single term deletions

Model:
IDCI_fac ~ HIC50ml_fac + cisternal_SAH
            Df Deviance    AIC       LRT Pr(>Chi)
<none>           380.53 386.53                   
HIC50ml_fac  1   380.53 384.53 0.0012142   0.9722
Adjusted LRT p-value for HIC50ml_fac: 0.972
---
> # VPLIV VOLUMNA HIC NA IDCI (ZVEZNO)
> # Preveri zvezen vpliv vplumna HIC na IDCI. Ali lahko večji HIC napove IDCI?
> model_vol <- glm(IDCI_fac ~ volume, data = df, family = binomial)
> extract_or_summary_auto(model_vol)
    Term    OR CI_lower CI_upper p_value
1 volume 0.988    0.954    1.014   0.407
> # Now I want you to compute the volume of HIC at which the volume becomes a statistically significant predictor
> library(pROC)
> roc_obj <- roc(df$IDCI_fac, df$volume, ci=TRUE, na.rm=TRUE)
Setting levels: control = No, case = Yes
Setting direction: controls > cases
> plot(roc_obj, print.thres = "best", print.thres.best.method = "youden")
> coords(roc_obj, "best", ret = c("threshold", "sensitivity", "specificity"))
  threshold sensitivity specificity
1       3.8         0.5   0.8404255
> #   threshold sensitivity specificity
> #         3.8         0.5   0.8404255
> # Using ROC curve analysis, a threshold HIC volume of 3.8 ml was identified as the optimal cut-off for predicting IDCI, yielding a sensitivity of 50% and a specificity of 84.0%.
> df$HIC3p8ml_fac <- with(df, ifelse(HIC == 1, ifelse(volume >= 3.8, 1L, 0L), NA_integer_))
> check_association(df, "HIC3p8ml_fac", "IDCI_fac")
--== Checking association between HIC3p8ml_fac and IDCI_fac ==--
---
                HIC3p8ml_fac
IDCI_fac outcome  0  1
             No  15 79
             Yes 11 11
Fisher p =  0.001386226
---
WALD LOGISTIC REGRESSION
          Term   OR CI_lower CI_upper p_value
1 HIC3p8ml_fac 0.19    0.068    0.516 0.00115

---
LRT
             Df Deviance Resid. Df Resid. Dev    Pr(>Chi)
NULL         NA       NA       115   112.6876          NA
HIC3p8ml_fac  1 10.42254       114   102.2651 0.001244869

---
> # VPLIV SUBTIPA HIC NA IDCI
> # Univariatna analiza na celi kohorti
> check_association(df, "HIC_subtype_fac", "IDCI_fac")
--== Checking association between HIC_subtype_fac and IDCI_fac ==--
---
                HIC_subtype_fac
IDCI_fac outcome No_HIC HIC1 HIC2 HIC3
             No     344   53   26   16
             Yes     46   11    8    3
Fisher p =  0.1550158
---
WALD LOGISTIC REGRESSION
                 Term    OR CI_lower CI_upper p_value
1 HIC_subtype_facHIC1 1.552    0.725    3.091  0.2310
2 HIC_subtype_facHIC2 2.301    0.928    5.188  0.0547
3 HIC_subtype_facHIC3 1.402    0.318    4.412  0.6020

---
LRT
                Df Deviance Resid. Df Resid. Dev  Pr(>Chi)
NULL            NA       NA       506   399.6666        NA
HIC_subtype_fac  3 4.261642       503   395.4050 0.2345624

---
> # Univariatna analiza samo na pacientih s HIC
> check_association(df_hic, "HIC_subtype_fac", "IDCI_fac")
--== Checking association between HIC_subtype_fac and IDCI_fac ==--
---
                HIC_subtype_fac
IDCI_fac outcome HIC1 No_HIC HIC2 HIC3
             No    53      0   26   16
             Yes   11      0    8    3
Fisher p =  0.7630001
---
WALD LOGISTIC REGRESSION
                 Term    OR CI_lower CI_upper p_value
1 HIC_subtype_facHIC2 1.483    0.518    4.116   0.451
2 HIC_subtype_facHIC3 0.903    0.188    3.331   0.886

---
LRT
                Df  Deviance Resid. Df Resid. Dev  Pr(>Chi)
NULL            NA        NA       116   113.1062        NA
HIC_subtype_fac  2 0.6992282       114   112.4070 0.7049601

---
> # HIC2 vs HIC1: not significant (p = 0.451)
> # HIC3 vs HIC1: not significant (p = 0.886)
> # check association between HIC1 against HIC2+3 
> df_hic$HIC1_vs_23 <- ifelse(df_hic$HIC_subtype_fac == "HIC1", "HIC1", "HIC2+3")
> df_hic$HIC1_vs_23 <- factor(df_hic$HIC1_vs_23, levels = c("HIC1","HIC2+3"))
> check_association(df_hic, "HIC1_vs_23", "IDCI_fac")
--== Checking association between HIC1_vs_23 and IDCI_fac ==--
---
                HIC1_vs_23
IDCI_fac outcome HIC1 HIC2+3
             No    53     42
             Yes   11     11
Fisher p =  0.6424349
---
WALD LOGISTIC REGRESSION
              Term    OR CI_lower CI_upper p_value
1 HIC1_vs_23HIC2+3 1.262    0.494    3.225   0.623

---
LRT
           Df  Deviance Resid. Df Resid. Dev  Pr(>Chi)
NULL       NA        NA       116   113.1062        NA
HIC1_vs_23  1 0.2408287       115   112.8654 0.6236083

---
> # p = 0.623
> # check association HIC2+3 vs No_HIC
> df$HIC23_vs_NoHIC <- ifelse(df$HIC == 0, "No_HIC",
+                             ifelse(df$HIC_subtype_fac %in% c("HIC2","HIC3"), "HIC2+3", NA))
> df$HIC23_vs_NoHIC <- factor(df$HIC23_vs_NoHIC, levels = c("No_HIC","HIC2+3"))
> check_association(df, "HIC23_vs_NoHIC", "IDCI_fac")
--== Checking association between HIC23_vs_NoHIC and IDCI_fac ==--
---
                HIC23_vs_NoHIC
IDCI_fac outcome No_HIC HIC2+3
             No     331     42
             Yes     46     11
Fisher p =  0.1263281
---
WALD LOGISTIC REGRESSION
                  Term    OR CI_lower CI_upper p_value
1 HIC23_vs_NoHICHIC2+3 1.885    0.871    3.812  0.0897

---
LRT
               Df Deviance Resid. Df Resid. Dev  Pr(>Chi)
NULL           NA       NA       429   336.4499        NA
HIC23_vs_NoHIC  1 2.641437       428   333.8085 0.1041094

---
> # Adjusted associations for SAH
> check_association_adjusted(df, "HIC_subtype_fac", "IDCI_fac", adjust_vars = c("cisternal_SAH"))
--== Checking association between HIC_subtype_fac and IDCI_fac ==--
---
                HIC_subtype_fac
IDCI_fac outcome No_HIC HIC1 HIC2 HIC3
             No     344   53   26   16
             Yes     46   11    8    3
Fisher p = 0.1550158 
---
WALD LOGISTIC REGRESSION (unadjusted)
                 Term    OR CI_lower CI_upper p_value
1 HIC_subtype_facHIC1 1.552    0.725    3.091  0.2310
2 HIC_subtype_facHIC2 2.301    0.928    5.188  0.0547
3 HIC_subtype_facHIC3 1.402    0.318    4.412  0.6020

---
LRT (unadjusted)
                Df Deviance Resid. Df Resid. Dev  Pr(>Chi)
NULL            NA       NA       506   399.6666        NA
HIC_subtype_fac  3 4.261642       503   395.4050 0.2345624

=== ADJUSTED ANALYSIS ===
Adjusting for: cisternal_SAH 
N (complete cases) = 494

WALD LOGISTIC REGRESSION (adjusted)
                 Term    OR CI_lower CI_upper  p_value
1 HIC_subtype_facHIC1 1.611    0.743    3.263 0.203000
2 HIC_subtype_facHIC2 1.687    0.673    3.857 0.235000
3 HIC_subtype_facHIC3 1.099    0.247    3.510 0.885000
4       cisternal_SAH 2.686    1.555    4.972 0.000799

---
LRT for HIC_subtype_fac (adjusted for cisternal_SAH )
Single term deletions

Model:
IDCI_fac ~ HIC_subtype_fac + cisternal_SAH
                Df Deviance    AIC    LRT Pr(>Chi)
<none>               378.40 388.40                
HIC_subtype_fac  3   380.93 384.93 2.5353   0.4689
Adjusted LRT p-value for HIC_subtype_fac: 0.469
---
> check_association_adjusted(df, "HIC23_vs_NoHIC", "IDCI_fac", adjust_vars = c("cisternal_SAH"))
--== Checking association between HIC23_vs_NoHIC and IDCI_fac ==--
---
                HIC23_vs_NoHIC
IDCI_fac outcome No_HIC HIC2+3
             No     331     42
             Yes     46     11
Fisher p = 0.1263281 
---
WALD LOGISTIC REGRESSION (unadjusted)
                  Term    OR CI_lower CI_upper p_value
1 HIC23_vs_NoHICHIC2+3 1.885    0.871    3.812  0.0897

---
LRT (unadjusted)
               Df Deviance Resid. Df Resid. Dev  Pr(>Chi)
NULL           NA       NA       429   336.4499        NA
HIC23_vs_NoHIC  1 2.641437       428   333.8085 0.1041094

=== ADJUSTED ANALYSIS ===
Adjusting for: cisternal_SAH 
N (complete cases) = 430

WALD LOGISTIC REGRESSION (adjusted)
                  Term    OR CI_lower CI_upper  p_value
1 HIC23_vs_NoHICHIC2+3 1.405    0.641    2.886 0.372000
2        cisternal_SAH 3.617    1.880    7.882 0.000378

---
LRT for HIC23_vs_NoHIC (adjusted for cisternal_SAH )
Single term deletions

Model:
IDCI_fac ~ HIC23_vs_NoHIC + cisternal_SAH
               Df Deviance    AIC     LRT Pr(>Chi)
<none>              316.58 322.58                 
HIC23_vs_NoHIC  1   317.34 321.34 0.76469   0.3819
Adjusted LRT p-value for HIC23_vs_NoHIC: 0.382
---
> check_association_adjusted(df_hic, "HIC_subtype_fac", "IDCI_fac", adjust_vars = c("cisternal_SAH"))
--== Checking association between HIC_subtype_fac and IDCI_fac ==--
---
                HIC_subtype_fac
IDCI_fac outcome HIC1 No_HIC HIC2 HIC3
             No    53      0   26   16
             Yes   11      0    8    3
Fisher p = 0.7630001 
---
WALD LOGISTIC REGRESSION (unadjusted)
                 Term    OR CI_lower CI_upper p_value
1 HIC_subtype_facHIC2 1.483    0.518    4.116   0.451
2 HIC_subtype_facHIC3 0.903    0.188    3.331   0.886

---
LRT (unadjusted)
                Df  Deviance Resid. Df Resid. Dev  Pr(>Chi)
NULL            NA        NA       116   113.1062        NA
HIC_subtype_fac  2 0.6992282       114   112.4070 0.7049601

=== ADJUSTED ANALYSIS ===
Adjusting for: cisternal_SAH 
N (complete cases) = 117

WALD LOGISTIC REGRESSION (adjusted)
                 Term    OR CI_lower CI_upper p_value
1 HIC_subtype_facHIC2 1.414    0.459    4.299   0.539
2 HIC_subtype_facHIC3 0.871    0.176    3.355   0.850
3       cisternal_SAH 1.124    0.405    3.350   0.826

---
LRT for HIC_subtype_fac (adjusted for cisternal_SAH )
Single term deletions

Model:
IDCI_fac ~ HIC_subtype_fac + cisternal_SAH
                Df Deviance    AIC     LRT Pr(>Chi)
<none>               112.36 120.36                 
HIC_subtype_fac  2   112.92 116.92 0.56192   0.7551
Adjusted LRT p-value for HIC_subtype_fac: 0.755
---
> # Do a box plot of HIC-patients only, and mark all IDCI patients with a cross, others with a dot.
> # Use dark green color for HIC_subtype 1, dark blue for 2, and dark red for 3.
> ggplot(df_hic, aes(x = HIC_subtype_fac, y = volume, fill = HIC_subtype_fac)) +
+   geom_boxplot(outlier.shape = NA, alpha = 0.3, color = "black") +
+   geom_point(aes(shape = IDCI_fac, color = HIC_subtype_fac),
+              position = position_jitter(width = 0.2, height = 0)) +
+   scale_shape_manual(values = c("No" = 16, "Yes" = 4)) +  # dot = 16, cross = 4
+   scale_fill_manual(values = c("HIC1" = "darkgreen",
+                                "HIC2" = "darkblue",
+                                "HIC3" = "darkred")) +
+   scale_color_manual(values = c("HIC1" = "darkgreen",
+                                 "HIC2" = "darkblue",
+                                 "HIC3" = "darkred")) +
+   labs(x = "HIC subtype", y = "HIC volume (ml)", 
+        shape = "IDCI status") +
+   theme_minimal(base_size = 14)
Warning messages:
1: Removed 1 row containing non-finite outside the scale range (`stat_boxplot()`). 
2: Removed 3 rows containing missing values or values outside the scale range (`geom_point()`). 
> ggplot(df_hic, aes(x = "All_HIC", y = volume)) +
+   geom_boxplot(outlier.shape = NA, alpha = 0.3, color = "black", fill = "gray80") +
+   geom_point(
+     aes(
+       x = ifelse(HIC_subtype_fac == "HIC1", 0.85,
+                  ifelse(HIC_subtype_fac == "HIC2", 1.00, 1.15)),  # offset subtypes
+       color = HIC_subtype_fac,
+       shape = IDCI_fac
+     ),
+     position = position_jitter(width = 0.05, height = 0)   # keep small jitter
+   ) +
+   scale_color_manual(values = c("HIC1" = "darkgreen",
+                                 "HIC2" = "darkblue",
+                                 "HIC3" = "darkred")) +
+   scale_shape_manual(values = c("No" = 16, "Yes" = 4)) +
+   labs(x = "HIC patients (all subtypes pooled)", 
+        y = "HIC volume (ml)",
+        color = "HIC subtype",
+        shape = "IDCI status") +
+   theme_minimal(base_size = 14)
```