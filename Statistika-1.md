Statistika na vseh možnih pacientih.

```
> n_patients <- nrow(df)
> cat("Number of patients included in the analysis:", n_patients, "\n")
Number of patients included in the analysis: 512 
> # mean age
> mean_age <- mean(df$age, na.rm = TRUE)
> sd_age   <- sd(df$age, na.rm = TRUE)
> cat("Mean age:", round(mean_age, 1), "±", round(sd_age, 1), "\n")
Mean age: 56.5 ± 13.8 
> # sex, female = 1, male = 2
> df$sex <- factor(df$sex, levels = c(1,2), labels = c("Female","Male"))
> sex_counts <- table(df$sex)
> sex_percent <- prop.table(sex_counts) * 100
> for (s in names(sex_counts)) {cat(s, ":", sex_counts[s], "patients (", round(sex_percent[s], 1), "%)\n")}
Female : 331 patients ( 64.6 %)
Male : 181 patients ( 35.4 %)
> # mean age
> mean_age <- mean(df$age, na.rm = TRUE)
> sd_age   <- sd(df$age, na.rm = TRUE)
> cat("Mean age:", round(mean_age, 1), "±", round(sd_age, 1), "\n")
Mean age: 56.5 ± 13.8 
> # sex, female = 1, male = 2
> df$sex <- factor(df$sex, levels = c(1,2), labels = c("Female","Male"))
> sex_counts <- table(df$sex)
> sex_percent <- prop.table(sex_counts) * 100
> for (s in names(sex_counts)) {cat(s, ":", sex_counts[s], "patients (", round(sex_percent[s], 1), "%)\n")}
Female : 0 patients ( NaN %)
Male : 0 patients ( NaN %)
> # report Hunt-Hess grade distribution across groups 1,2,3,4,5 (variable: Hunt_Hess)
> hh_counts <- table(df$Hunt_Hess, useNA = "no")
> hh_percent <- prop.table(hh_counts) * 100
> for (g in names(hh_counts)) {cat("Hunt–Hess grade", g, ":", hh_counts[g], "patients (", round(hh_percent[g], 1), "%)\n")}
Hunt–Hess grade 1 : 165 patients ( 32.4 %)
Hunt–Hess grade 2 : 126 patients ( 24.8 %)
Hunt–Hess grade 3 : 81 patients ( 15.9 %)
Hunt–Hess grade 4 : 45 patients ( 8.8 %)
Hunt–Hess grade 5 : 92 patients ( 18.1 %)
> # now also just join hunt-hess 1-3 (good) and hunt-hess 4-5 (poor) and report their distribution and percentage
> df$HH_group <- ifelse(df$Hunt_Hess %in% 1:3, "Good (I–III)", "Poor (IV–V)")
> hhg_counts <- table(df$HH_group)
> hhg_percent <- prop.table(hhg_counts) * 100
> for (g in names(hhg_counts)) {cat(g, ":", hhg_counts[g], "patients (", round(hhg_percent[g], 1), "%)\n")}
Good (I–III) : 372 patients ( 72.7 %)
Poor (IV–V) : 140 patients ( 27.3 %)
> n_missing <- sum(is.na(df$HH_group))
> cat("Missing Hunt–Hess data:", n_missing, "patients (",round(100 * n_missing / nrow(df), 1), "%)\n")
Missing Hunt–Hess data: 0 patients ( 0 %)
> # add distribution for treatment modality: microsurgical clipping (1) vs endovascular coiling (2)
> df$treatment_modality <- factor(df$treatment_modality,
+                                 levels = c(1,2),
+                                 labels = c("Microsurgical clipping", "Endovascular coiling"))
> tm_counts <- table(df$treatment_modality)
> tm_percent <- prop.table(tm_counts) * 100
> for (m in names(tm_counts)) {
+   cat(m, ":", tm_counts[m], "patients (", round(tm_percent[m], 1), "%)\n")
+ }
Microsurgical clipping : 67 patients ( 13.1 %)
Endovascular coiling : 445 patients ( 86.9 %)
> # add descriptive statistics analysis for midline shift (in mm), variable: midline_shift
> # also report how many patients don't have this data
> mid_mean <- mean(df$midline_shift, na.rm = TRUE)
> mid_sd   <- sd(df$midline_shift, na.rm = TRUE)
> mid_med  <- median(df$midline_shift, na.rm = TRUE)
> mid_iqr  <- IQR(df$midline_shift, na.rm = TRUE)
> n_missing <- sum(is.na(df$midline_shift))
> cat("Midline shift: mean", round(mid_mean, 1), "±", round(mid_sd, 1),
+     "| median", round(mid_med, 1),
+     "[", round(quantile(df$midline_shift, 0.25, na.rm = TRUE), 1), ";",
+     round(quantile(df$midline_shift, 0.75, na.rm = TRUE), 1), "] mm\n")
Midline shift: mean 1.4 ± 2.8 | median 0 [ 0 ; 2 ] mm
> cat("Number of patients without midline shift data:", n_missing, "\n")
Number of patients without midline shift data: 29 
> # add descriptive statistics for Fisher CT grading scale
> #   1: no subarachnoid blood
> #   2: diffuse or vertical layers <1 mm thick
> #   3: localized clot or vertical layer >= 1mm thick
> #   4: intracerebral or IV clot with diffuse or no SAH
> #   also report number of patients with missing data
> df$Fisher_fac <- factor(df$Fisher,
+                         levels = c(1, 2, 3, 4),
+                         labels = c("1: No SAH",
+                                    "2: Diffuse / <1 mm layer",
+                                    "3: Localized clot / ≥1 mm layer",
+                                    "4: ICH or IVH ± diffuse/no SAH"))
> fish_counts  <- table(df$Fisher_fac, useNA = "no")
> fish_percent <- prop.table(fish_counts) * 100
> for (g in names(fish_counts)) {cat(g, ":", fish_counts[g], "patients (", round(fish_percent[g], 1), "%)\n")}
1: No SAH : 23 patients ( 4.6 %)
2: Diffuse / <1 mm layer : 119 patients ( 23.9 %)
3: Localized clot / ≥1 mm layer : 158 patients ( 31.7 %)
4: ICH or IVH ± diffuse/no SAH : 198 patients ( 39.8 %)
```