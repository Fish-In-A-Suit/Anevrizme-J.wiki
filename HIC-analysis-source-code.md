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