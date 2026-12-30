suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(survey); library(mice)
})

ROOT <- Sys.getenv("PROJECT_ROOT", getwd())
RES  <- Sys.getenv("NHANES_RESULTS_DIR", file.path(ROOT, "3_Results", "1_NHANES_Analysis", "models"))
OLD  <- file.path(ROOT, "3_Results", "1_NHANES_Analysis")
dir.create(RES, showWarnings = FALSE, recursive = TRUE)
set.seed(42)
options(survey.lonely.psu = "adjust")

main <- fread(file.path(ROOT, "2_Data", "1_NHANES", "diq_1999_2020",
                        "nhanes_1999_2020_diabetic_with_dr.csv"))
cov  <- fread(file.path(RES, "nhanes_extra_covariates.csv"))
ph   <- fread(file.path(RES, "nhanes_photographic_dr.csv"))
cat(sprintf("\nMain n=%d, covariate rows=%d, photo rows=%d\n",
            nrow(main), nrow(cov), nrow(ph)))

d <- merge(main, cov[, -"CYCLE"], by = "SEQN", all.x = TRUE, sort = FALSE)
d <- merge(d, ph[, .(SEQN, photo_any_dr, photo_severity4, photo_gradable)],
           by = "SEQN", all.x = TRUE, sort = FALSE)

d[, cycle_num := as.numeric(factor(CYCLE, levels = c(
  "1999-2000","2001-2002","2003-2004","2005-2006","2007-2008",
  "2009-2010","2011-2012","2013-2014","2015-2016","2017-2020")))]

d[, weight_combined := weight_2yr / ifelse(CYCLE == "2017-2020", 3.2, 2)]

d[, `:=`(
  diabetes_duration = ifelse(is.na(age_at_dx) | age_at_dx < 1 | age_at_dx > age,
                             NA_real_, age - age_at_dx),
  insulin_use = as.numeric(insulin_now == 1),
  glucose_meds = as.numeric(oral_glucose_meds == 1),
  bp_med = as.numeric(bp_med_or_hypertension == 1),
  smoking = factor(smoking_3level, levels = c(1, 2, 3),
                   labels = c("never", "former", "current")),
  pir = as.numeric(INDFMPIR),
  bmi = as.numeric(BMI),
  scr = as.numeric(Creatinine),
  age_y = as.numeric(age),
  female = as.numeric(sex == 2)
)]
kappa <- ifelse(d$female == 1, 0.7, 0.9)
alpha <- ifelse(d$female == 1, -0.241, -0.302)
d[, egfr := 142 * pmin(scr / kappa, 1)^alpha * pmax(scr / kappa, 1)^(-1.200) *
      0.9938^age_y * ifelse(female == 1, 1.012, 1)]
d[!is.finite(egfr) | scr <= 0, egfr := NA_real_]
d[, log_uacr := log(uacr_mg_g)]
d[!is.finite(log_uacr), log_uacr := NA_real_]

cat("\n=== Additional covariate availability (n of 7197) ===\n")
print(as.data.frame(d[, .(
  age=sum(!is.na(age_y)), diabetes_duration=sum(!is.na(diabetes_duration)),
  insulin_use=sum(!is.na(insulin_use)), glucose_meds=sum(!is.na(glucose_meds)),
  bp_med=sum(!is.na(bp_med)), smoking=sum(!is.na(smoking)),
  pir=sum(!is.na(pir)), bmi=sum(!is.na(bmi)), egfr=sum(!is.na(egfr)),
  log_uacr=sum(!is.na(log_uacr)))]))

flow <- data.table(
  step = c("NHANES 1999-2020 participants in merged analytic file (diabetes, >=40 y, DR data)",
           "With a valid DIQ080 self-reported DR outcome",
           "With complete age/sex/race/PSU/stratum/weight",
           "Complete case for the 6 VIF-screened exposure variables",
           "2005-2006 and 2007-2008 cycles (retinal photography performed)",
           "Of those: gradable retinal images",
           "Of those: any retinopathy on photography"),
  n = c(nrow(main),
        sum(!is.na(d$DR)),
        sum(complete.cases(d[, .(DR, age, sex, race, psu, strata, weight_combined)])),
        sum(complete.cases(d[, .(DR, HbA1c, Hemoglobin, Hematocrit, Creatinine,
                                 DBP, UricAcid, age, sex, race, psu, strata,
                                 weight_combined)])),
        sum(d$CYCLE %in% c("2005-2006", "2007-2008")),
        sum(d$CYCLE %in% c("2005-2006", "2007-2008") &
              !is.na(d$photo_gradable) & d$photo_gradable == 1),
        sum(d$CYCLE %in% c("2005-2006", "2007-2008") &
              !is.na(d$photo_any_dr) & d$photo_any_dr == 1)))
fwrite(flow, file.path(RES, "nhanes_participant_flow.csv"))
cat("\n=== Participant flow ===\n"); print(as.data.frame(flow))

weights <- data.table(
  cycle = sort(unique(d$CYCLE)),
  source_weight_variable = c(rep("WTMEC2YR", 9), "WTMECPRP"),
  cycle_years = c(rep(2, 9), 3.2),
  combined_weight = "weight_2yr / CYCLE_YEARS",
  note = c(rep("2-year MEC examination weight", 9),
           "2017-March 2020 pre-pandemic file covers 3.2 years; weight divided by 3.2"))
fwrite(weights, file.path(RES, "nhanes_weight_combination.csv"))
cat("\n=== Weight combination ===\n"); print(as.data.frame(weights))

fit_one <- function(dat, rhs, outcome = "DR", design = NULL) {
  form <- as.formula(paste0(outcome, " ~ ", rhs))
  vars <- all.vars(form)
  keep <- complete.cases(dat[, vars, with = FALSE])
  if (sum(keep) < 100) return(NULL)
  des <- if (is.null(design)) {
    svydesign(ids = ~psu, strata = ~strata, weights = ~weight_combined,
              data = dat[keep], nest = TRUE)
  } else design
  fit <- tryCatch(svyglm(form, design = des, family = quasibinomial()),
                  error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  cf <- coef(fit); vv <- vcov(fit)
  data.table(term = names(cf), beta = as.numeric(cf),
             se = sqrt(diag(vv)), n = sum(keep))
}

pool_mi <- function(lst) {
  z <- rbindlist(lst)
  z[, {
    U <- mean(se^2)
    B <- if (.N > 1) var(beta) else 0
    .(beta = mean(beta), se = sqrt(U + (1 + 1/.N) * B), n = round(mean(n)))
  }, by = term]
}

impute_vars <- c("DR","HbA1c","Hemoglobin","Hematocrit","Creatinine","DBP",
                 "UricAcid","SBP","HDL","Platelet","WBC","BMI","Waist",
                 "age","sex","race","cycle_num","weight_combined","psu","strata",
                 "diabetes_duration","insulin_use","glucose_meds","bp_med",
                 "smoking","pir","bmi","egfr","log_uacr")
impute_vars <- intersect(impute_vars, names(d))
imp_dat <- as.data.frame(d[, ..impute_vars])

cat("\n=== Running MICE (m=10, maxit=10) ===\n")
imp <- tryCatch({
  meth <- make.method(imp_dat)

  for (v in c("DR","weight_combined","psu","strata","cycle_num","age","sex","race"))
    if (v %in% names(meth)) meth[v] <- ""
  if ("smoking" %in% names(meth)) meth["smoking"] <- "polyreg"
  mice(imp_dat, m = 10, maxit = 10, method = meth, seed = 42, printFlag = FALSE)
}, error = function(e) { cat("MICE failed:", conditionMessage(e), "\n"); NULL })

use_mi <- !is.null(imp)
cat(sprintf("Multiple imputation %s\n", ifelse(use_mi, "used", "NOT used; complete-case fallback")))

run_models <- function(rhs_list, outcome = "DR", tag = "") {
  out <- list()
  for (nm in names(rhs_list)) {
    fits <- list()
    if (use_mi) {
      for (i in seq_len(imp$m)) {
        di <- as.data.table(complete(imp, i))

        if (all(c("bmi", "BMI") %in% names(di))) {
          di[is.na(bmi), bmi := BMI]
          di[is.na(BMI), BMI := bmi]
        }
        f <- fit_one(di, rhs_list[[nm]], outcome)
        if (!is.null(f)) fits[[length(fits) + 1]] <- f
      }
    } else {
      f <- fit_one(d, rhs_list[[nm]], outcome)
      if (!is.null(f)) fits[[1]] <- f
    }
    if (!length(fits)) { cat(sprintf("  %-28s FAILED\n", nm)); next }
    pooled <- pool_mi(fits)
    pooled[, `:=`(model = nm, analysis = tag)]
    pooled[, `:=`(OR = exp(beta), CI_low = exp(beta - 1.96 * se),
                  CI_high = exp(beta + 1.96 * se))]
    pooled[, `:=`(t = beta / se,
                  P = 2 * pt(-abs(beta / se), df = pmax(9, n - 1)))]
    pooled[, FDR := p.adjust(P, method = "BH")]
    out[[nm]] <- pooled
    cat(sprintf("  %-28s n=%d terms=%d\n", nm, pooled$n[1], nrow(pooled)))
  }
  rbindlist(out, fill = TRUE)
}

base_rhs <- "age + sex + race + cycle_num"
m3r  <- "HbA1c + Creatinine + DBP + UricAcid + Hemoglobin + age + sex + race + cycle_num"
m4   <- paste(m3r, "+ diabetes_duration + insulin_use + glucose_meds + bp_med",
              "+ bmi + smoking + pir + egfr + log_uacr")
m4_no_kidney <- paste(m3r, "+ diabetes_duration + insulin_use + glucose_meds + bp_med",
                      "+ bmi + smoking + pir")

rhs <- list(
  M3_retain_haemoglobin = m3r,
  M4_extended_confounders = m4,
  M4b_extended_without_kidney = m4_no_kidney,
  M1_HbA1c = "HbA1c",
  M2_HbA1c = paste("HbA1c", base_rhs, sep = " + ")
)
res_main <- run_models(rhs, "DR", "self-reported DR, 1999-2020")
fwrite(res_main, file.path(RES, "nhanes_revised_models.csv"))
cat("\n=== Revised NHANES models ===\n")
print(as.data.frame(res_main[, .(model, term, OR, CI_low, CI_high, P, FDR, n)]))

expo <- c("HbA1c", "Hemoglobin", "Hematocrit", "Creatinine", "DBP", "UricAcid",
          "SBP", "Platelet", "WBC", "HDL", "BMI", "Waist")
elab <- c(HbA1c = "HbA1c (%)", Hemoglobin = "Hemoglobin (g/dL)",
          Hematocrit = "Hematocrit (%)", Creatinine = "Creatinine (mg/dL)",
          DBP = "Diastolic BP (mmHg)", UricAcid = "Uric Acid (mg/dL)",
          SBP = "Systolic BP (mmHg)", Platelet = "Platelet (10\u00b3/\u03bcL)",
          WBC = "WBC (10\u00b3/\u03bcL)", HDL = "HDL (mg/dL)",
          TotalChol = "Total Chol (mg/dL)", BMI = "BMI (kg/m\u00b2)",
          Waist = "Waist (cm)")
eunit <- c(HbA1c = "per 1 %-point (1 % NGSP)", Hemoglobin = "per 1 g/dL",
           Hematocrit = "per 1 %", Creatinine = "per 1 mg/dL",
           UricAcid = "per 1 mg/dL", DBP = "per 1 mmHg", SBP = "per 1 mmHg",
           HDL = "per 1 mg/dL", TotalChol = "per 1 mg/dL",
           Platelet = "per 1000 cells/uL", WBC = "per 1000 cells/uL",
           BMI = "per 1 kg/m2", Waist = "per 1 cm")

pull_term <- function(rhs, tgt) {
  fits <- list()
  if (use_mi) {
    for (i in seq_len(imp$m)) {
      di <- as.data.table(complete(imp, i))
      if (all(c("bmi", "BMI") %in% names(di))) {
        di[is.na(bmi), bmi := BMI]
        di[is.na(BMI), BMI := bmi]
      }
      f <- fit_one(di, rhs)
      if (!is.null(f) && tgt %in% f$term) fits[[length(fits) + 1]] <- f[f$term == tgt]
    }
  } else {
    f <- fit_one(d, rhs)
    if (!is.null(f) && tgt %in% f$term) fits[[1]] <- f[f$term == tgt]
  }
  if (!length(fits)) return(NULL)
  pool_mi(fits)[, .(coef = beta, se = se, OR = exp(beta),
                    CI_lower = exp(beta - 1.96 * se),
                    CI_upper = exp(beta + 1.96 * se),
                    P_value = 2 * pt(-abs(beta / se), df = pmax(9, n - 1)),
                    n = n)]
}

cat("\n=== Refitting the three nested models with the revised weights ===\n")
rows <- list()
for (v in expo) {
  for (spec in list(list("1_univariable", v),
                    list("2_age_sex_race_cycle_adjusted",
                         paste(v, "age + sex + race + cycle_num", sep = " + ")))) {
    r <- pull_term(spec[[2]], v)
    if (is.null(r)) { cat(sprintf("  %-10s %-28s FAILED\n", v, spec[[1]])); next }
    rows[[length(rows) + 1]] <- cbind(
      data.table(Variable = v, Variable_Label = elab[v], Model = spec[[1]],
                 OR_unit = eunit[v]), r)
  }
}
three12 <- rbindlist(rows, fill = TRUE)
three12[, P_FDR := p.adjust(P_value, method = "BH"), by = Model]

m3_keep <- c("HbA1c", "Creatinine", "UricAcid", "DBP")
m3_rhs  <- paste(c(m3_keep, "age", "sex", "race", "cycle_num"), collapse = " + ")
m3rows  <- rbindlist(lapply(m3_keep, function(v) {
  r <- pull_term(m3_rhs, v)
  if (is.null(r)) return(NULL)
  cbind(data.table(Variable = v, Variable_Label = elab[v],
                   Model = "3_fully_adjusted", OR_unit = eunit[v]), r)
}), fill = TRUE)
m3rows[, P_FDR := p.adjust(P_value, method = "BH")]

three_new <- rbindlist(list(three12, m3rows), fill = TRUE)
three_new[, Significant_FDR := P_FDR < 0.05]
three_new[, Source := "refit_revised_weights"]

setcolorder(three_new, c("Variable", "Variable_Label", "coef", "se", "OR",
                         "CI_lower", "CI_upper", "P_value", "P_FDR",
                         "Significant_FDR", "Model", "OR_unit", "Source"))
setorder(three_new, Model, P_value)
fwrite(three_new, file.path(RES, "nhanes_three_model_table.csv"))
cat("\n=== Three-model table (re-estimated, revised weights) ===\n")
print(as.data.frame(three_new[, .(Model, Variable, OR, CI_lower, CI_upper,
                                  P_value, P_FDR)]))

photo <- d[CYCLE %in% c("2005-2006", "2007-2008") & photo_gradable == 1 &
             !is.na(photo_any_dr), ]
photo[, DR_photo := as.numeric(photo_any_dr)]
cat(sprintf("\n=== Photographic outcome: n=%d, DR+ = %d (%.1f%%) ===\n",
            nrow(photo), sum(photo$DR_photo), 100 * mean(photo$DR_photo)))

run_photo <- function(rhs_list) {
  out <- list()
  for (nm in names(rhs_list)) {
    f <- fit_one(photo, rhs_list[[nm]], "DR_photo")
    if (is.null(f)) { cat(sprintf("  %-28s FAILED\n", nm)); next }
    f[, `:=`(model = nm, analysis = "photographic DR, 2005-2008, complete case")]
    f[, `:=`(OR = exp(beta), CI_low = exp(beta - 1.96 * se),
             CI_high = exp(beta + 1.96 * se))]
    f[, P := 2 * pnorm(-abs(beta / se))]
    f[, FDR := p.adjust(P, method = "BH")]
    out[[nm]] <- f
  }
  rbindlist(out, fill = TRUE)
}
res_photo <- run_photo(list(
  photo_univariable_HbA1c = "HbA1c",
  photo_univariable_creatinine = "Creatinine",
  photo_univariable_uricacid = "UricAcid",
  photo_univariable_DBP = "DBP",
  photo_univariable_haemoglobin = "Hemoglobin",
  photo_fully_adjusted = m3r,
  photo_extended = m4_no_kidney))
fwrite(res_photo, file.path(RES, "nhanes_photographic_sensitivity.csv"))
cat("\n=== Photographic sensitivity (exposure terms only) ===\n")
print(as.data.frame(res_photo[term %in% c("HbA1c","Creatinine","UricAcid","DBP",
                                          "Hemoglobin"),
                              .(model, term, OR, CI_low, CI_high, P, n)]))

agree <- photo[, .(
  n = .N,
  selfreport_DR_pos = sum(DR == 1, na.rm = TRUE),
  photo_DR_pos = sum(DR_photo == 1),
  concordant = sum(DR == DR_photo, na.rm = TRUE),
  both_positive = sum(DR == 1 & DR_photo == 1, na.rm = TRUE),
  selfreport_only = sum(DR == 1 & DR_photo == 0, na.rm = TRUE),
  photo_only = sum(DR == 0 & DR_photo == 1, na.rm = TRUE),
  both_negative = sum(DR == 0 & DR_photo == 0, na.rm = TRUE))]
agree[, `:=`(
  concordance_pct = round(100 * concordant / n, 1),
  selfreport_sensitivity_pct = round(100 * both_positive / photo_DR_pos, 1),
  selfreport_specificity_pct = round(100 * both_negative / (n - photo_DR_pos), 1),
  selfreport_ppv_pct = round(100 * both_positive / selfreport_DR_pos, 1))]
fwrite(agree, file.path(RES, "nhanes_outcome_agreement.csv"))
cat("\n=== Self-report vs photographic outcome agreement ===\n")
print(as.data.frame(agree))

cat(sprintf("\nAll NHANES outputs written to %s\n", RES))

_si_f <- Sys.getenv("SESSIONINFO_FILE", file.path(tempdir(), "sessionInfo_analysis.txt"))
capture.output(sessionInfo(), file = _si_f)
message("sessionInfo written to ", _si_f)
