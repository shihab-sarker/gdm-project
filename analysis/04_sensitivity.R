# 04_sensitivity.R
# Sensitivity analyses on both glucose scales (Tables S4 and S5), other glucose thresholds, and
# checks of the adjusted model. Needs the files made by 01_data.R.

source(here::here("analysis", "00_setup.R"))
design  <- survey_design(readRDS(women_2022_file))
designs <- on_both_scales(function(scale) women_on_scale(design, scale))
numbers <- c()

# ---- 1. Functions ---------------------------------------------------------------------------

# One row of the tables: number of women, prevalence, and the ratio of GDM between the highest and
# lowest wealth and between urban and rural women. vars: variables of the model
analysis <- function(name, d, vars = covariates, vars_urban = vars, fit = fit_poisson) {
  wealth <- filter(ratios(fit(d, vars)), grepl("^wealth.*Highest", term))
  urban  <- filter(ratios(fit(d, vars_urban)), term == "residenceUrban")
  data.frame(
    Analysis = name, n = nrow(d), "GDM, %" = num(gdm_percent(d)$percent, 1),
    "Adjusted PR (95% CI): Highest vs lowest wealth" = with(wealth, fmt_ci(ratio, low, high)),
    "Adjusted PR (95% CI): Urban vs rural" = with(urban, fmt_ci(ratio, low, high)),
    check.names = FALSE)
}

# The variables of the main model with one of them replaced by another
with_instead_of <- function(new, old) replace(covariates, covariates == old, new)

# Women with a strong influence on the logistic model: without them, a coefficient changes by
# more than 3 / sqrt(n) standard errors (DFBETAS, Li and Valliant 2011)
influential <- function(d) {
  m <- fit_logistic(d)
  dfbetas <- abs(leave_one_out(m) / as.numeric(SE(m)))[-1, ]              # without the intercept
  apply(dfbetas, 2, max) > 3 / sqrt(nrow(d))
}

# ---- 2. Tables S4 and S5 --------------------------------------------------------------------

strong <- lapply(designs, influential)

sensitivity_table <- function(scale) {
  d <- designs[[scale]]
  # With the women of 7.0 mmol/L or above, counted as GDM
  all <- subset(design, in_sample & !known_diabetes)
  all$variables$gdm <- as.numeric(all$variables[[paste0("fpg_", scale)]] >= gdm_from)
  # Women analysed on both scales
  both <- subset(d, !is.na(gdm_unconverted) & !is.na(gdm_released))

  table <- rbind(
    analysis("S0 Main analysis", d),
    analysis("S1 Outcome includes FPG of 7.0 mmol/L or above", all),
    analysis("S2 Only women 6 or more months pregnant", subset(d, month >= 6),
             setdiff(covariates, "trimester")),
    analysis("S3 Excluding women 1-2 months pregnant", subset(d, month >= 3)),
    analysis("S4 Age groups split at 30 years", d, with_instead_of("I(age >= 30)", "age_group")),
    analysis("S5 Age as a continuous variable", d, with_instead_of("age", "age_group")),
    analysis("S6 Also adjusted for education", d, c(covariates, "education")),
    analysis("S7 Also adjusted for hypertension", d, c(covariates, "hypertension")),
    analysis("S8 Measured BMI instead of pre-pregnancy BMI", d,
             with_instead_of("bmi_measured", "bmi")),
    analysis("S9 Excluding women not tested on the day of a fasting appointment",
             subset(d, tested_on_fast_day)),
    analysis("S10 Unweighted prevalence", d),
    analysis("S11 Excluding women who drank anything but water within 8 hours",
             subset(d, !drank_within_8h)),
    analysis("S12 National wealth quintiles instead of tertiles", d,
             with_instead_of("wealth_national", "wealth")),
    analysis("S13 Also adjusted for division", d, c(covariates, "division")),
    analysis("S14 Weeks of pregnancy instead of trimester", d,
             with_instead_of("weeks", "trimester")),
    analysis("S15 Excluding influential women", subset(d, !strong[[scale]])),
    analysis(paste("S16 Same", nrow(both), "women on both scales"), both),
    analysis("S17 Odds ratios instead of prevalence ratios", d, fit = fit_logistic),
    analysis("S18 Adjusted for age group and trimester only", d,
             c("wealth", "age_group", "trimester"), c("residence", "age_group", "trimester")))

  # S10 has no model, and the prevalence without the women of S15 has no meaning
  table[startsWith(table$Analysis, "S10"), 3:5] <- c(num(100 * mean(d$variables$gdm), 1), "-", "-")
  table[startsWith(table$Analysis, "S15"), 3]   <- "-"
  table
}
save_table(sensitivity_table("unconverted"), "tableS4",
           "Table S4. Sensitivity analyses of GDM on the unconverted glucose scale, BDHS 2022")
save_table(sensitivity_table("released"), "tableS5",
           "Table S5. Sensitivity analyses of GDM on the released glucose scale, BDHS 2022")

# ---- 3. Other thresholds for GDM on the unconverted scale -----------------------------------

# 82 mg/dL (4.56 mmol/L) is the same as 5.1 mmol/L on the released scale
thresholds <- bind_rows(lapply(sort(c((44:54) / 10, 82 / 18)), function(from) {
  analysis(num(from, 2), update(designs$unconverted, gdm = as.numeric(fpg >= from)))
}))
names(thresholds)[1] <- "GDM from (mmol/L)"
save_table(thresholds, "thresholds",
           "Other glucose thresholds for GDM on the unconverted scale, BDHS 2022")

# ---- 4. Checks of the adjusted logistic model -----------------------------------------------

# Collinearity: generalised variance inflation factor of each variable, GVIF^(1 / (2 df)) (Fox and
# Monette 1992). It is 1 if a variable is not related to the others
gvif <- function(model) {
  R  <- cov2cor(vcov(model)[-1, -1])
  of <- attr(model.matrix(model), "assign")[-1]           # the variable of each coefficient
  sapply(unique(of), function(k) {
    i <- of == k
    (det(R[i, i, drop = FALSE]) * det(R[!i, !i, drop = FALSE]) / det(R))^(1 / (2 * sum(i)))
  })
}

for (scale in names(scales)) {
  d <- designs[[scale]]
  largest <- max(gvif(fit_logistic(d)))
  numbers[paste0("Collinearity, largest GVIF^(1/(2 df)), ", scale)] <- num(largest, 2)
  numbers[paste0("Goodness of fit, p value, ", scale)]              <- num(goodness_of_fit(d), 2)
  numbers[paste0("Influential women left out in S15, ", scale)]     <- sum(strong[[scale]])
}
save_numbers(numbers, "numbers_04_sensitivity",
             "Numbers in the text: sensitivity analyses and model checks")
