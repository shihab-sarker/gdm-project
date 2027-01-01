# 02_models.R
# Prevalence of GDM and prevalence ratios on both glucose scales: Tables 2, 3 and S2, and the
# numbers about them in the text. Needs the files made by 01_data.R.

source(here::here("analysis", "00_setup.R"))
women   <- readRDS(women_2022_file)
design  <- survey_design(women)
designs <- on_both_scales(function(scale) women_on_scale(design, scale))
numbers <- c()                                          # numbers that stand only in the text

# ---- 1. Prevalence of GDM by characteristic (Table 2) ---------------------------------------

# Number and weighted percentage of women with GDM in each category of a variable, and the
# p value of Pearson's chi-square test with the Rao-Scott correction
table2_category <- function(d, var) {
  f <- reformulate(c(var, "gdm"))
  n <- xtabs(f, d$variables)[, "1"]
  percent <- 100 * prop.table(svytable(f, d), 1)[, "1"]
  p <- svychisq(f, d)$p.value
  data.frame(gdm = n_percent(n, percent), p = first_row(fmt_p(p), length(n)))
}

vars   <- c("age_group", "education", "residence", "wealth", "trimester")
table2 <- rbind(c("All women", "Total"), table_rows(women, vars)[1:2])
for (scale in names(scales)) {
  d   <- designs[[scale]]
  all <- gdm_percent(d)
  table2[paste0(scales[[scale]], ": ", c("GDM, n (%)", "p value"))] <-
    rbind(c(n_percent(all$cases, all$percent), "-"),
          do.call(rbind, lapply(vars, function(v) table2_category(d, v))))
}
save_table(table2, "table2",
           "Table 2. Prevalence of gestational diabetes mellitus (GDM), BDHS 2022")

# ---- 2. Prevalence by completed month of pregnancy (Table S2) -------------------------------

tableS2 <- data.frame("Completed month of pregnancy" = c(1:8, "9 or more"), check.names = FALSE)
for (scale in names(scales)) {
  r <- bind_rows(lapply(1:9, function(m) {
    gdm_percent(subset(designs[[scale]], pmin(month, 9) == m))
  }))
  tableS2[[paste0(scales[[scale]], ": GDM, n/N")]] <- paste0(r$cases, "/", r$n)
  tableS2[[paste0(scales[[scale]], ": GDM, % (95% CI)")]] <- fmt_ci(r$percent, r$low, r$high, 1)
}
save_table(tableS2, "tableS2",
           "Table S2. Prevalence of GDM by completed month of pregnancy at testing, BDHS 2022")

# ---- 3. Crude and adjusted prevalence ratios (Table 3) --------------------------------------

rows   <- table_rows(women, covariates)
table3 <- rows[1:2]
# Prevalence ratios in the order of the rows of the table; 1.00 is the reference category
pr_column <- function(r) {
  r <- r[match(rows$term, r$term), ]
  ifelse(is.na(r$ratio), "1.00", fmt_ci(r$ratio, r$low, r$high))
}
for (scale in names(scales)) {
  d <- designs[[scale]]
  crude    <- bind_rows(lapply(covariates, function(v) ratios(fit_poisson(d, v))))   # one at a time
  adjusted <- ratios(fit_poisson(d))                                                 # all together
  table3[[paste0(scales[[scale]], ": Crude PR (95% CI)")]]    <- pr_column(crude)
  table3[[paste0(scales[[scale]], ": Adjusted PR (95% CI)")]] <- pr_column(adjusted)
}
save_table(table3, "table3",
           "Table 3. Crude and adjusted prevalence ratios (PR) for gestational diabetes, BDHS 2022")

# ---- 4. Do the prevalence ratios differ between the two scales? -----------------------------

# Both adjusted models are fitted again in each of the 1,000 bootstrap samples. Column 1 of the
# weights has the sampling weights themselves, the other columns have the bootstrap weights
sample <- filter(women, in_sample)
w      <- cbind(sample$weight, readRDS(bootstrap_file))

log_pr <- function(scale, w) {
  m <- glm(reformulate(covariates, paste0("gdm_", scale)), quasipoisson(), sample, weights = w)
  coef(m)[c("residenceUrban", "wealthHighest")]
}
b <- on_both_scales(function(scale) apply(w, 2, function(w) log_pr(scale, w)))

ratio_ci <- function(log_ratio) {
  r <- exp(bootstrap_ci(log_ratio))
  fmt_ci(r$est, r$low, r$high)
}
numbers["PR for urban residence, unconverted / released scale"] <-
  ratio_ci(b$unconverted["residenceUrban", ] - b$released["residenceUrban", ])
numbers["PR for highest wealth, unconverted / released scale"] <-
  ratio_ci(b$unconverted["wealthHighest", ] - b$released["wealthHighest", ])
for (scale in names(scales)) {
  numbers[paste0("PR for urban residence / PR for highest wealth, ", scale)] <-
    ratio_ci(b[[scale]]["residenceUrban", ] - b[[scale]]["wealthHighest", ])
}

# ---- 5. Women without known diabetes, whatever their glucose value --------------------------

no_diabetes <- subset(design, in_sample & !known_diabetes)

# Differences in fasting glucose (%) from a linear regression of its logarithm
for (scale in names(scales)) {
  f <- reformulate(covariates, paste0("log(fpg_", scale, ")"))
  r <- ratios(svyglm(f, no_diabetes))
  r[c("ratio", "low", "high")] <- 100 * (r[c("ratio", "low", "high")] - 1)
  labels <- c(residenceUrban = "urban vs rural", wealthHighest = "highest vs lowest wealth")
  for (t in names(labels)) {
    numbers[paste0("Difference in mean fasting glucose (%), ", labels[[t]], ", ", scale)] <-
      with(r[r$term == t, ], fmt_ci(ratio, low, high, 1))
  }
}

# Women who reach 5.1 mmol/L only because of the factor of 1.11
moved <- update(no_diabetes,
                gdm = as.numeric(fpg_unconverted < gdm_from & fpg_released >= gdm_from))
r <- gdm_percent(moved)
numbers["Women moved over 5.1 mmol/L by the factor, n/N (%)"] <-
  paste0(r$cases, "/", r$n, " (", num(r$percent, 1), ")")

# Hours between the last meal and the test, by trimester
for (t in levels(women$trimester)) {
  q <- svyquantile(~hours_since_meal, subset(no_diabetes, trimester == t), 0.5, ci = FALSE)
  numbers[paste0("Median hours since eating, trimester: ", t)] <- num(coef(q), 1)
}

# Were urban women tested earlier in pregnancy than rural women?
d <- designs$released
first <- 100 * prop.table(svytable(~residence + trimester, d), 1)[, "First"]
numbers["In the first trimester (%), urban women"] <- num(first[["Urban"]], 1)
numbers["In the first trimester (%), rural women"] <- num(first[["Rural"]], 1)
numbers["Trimester by residence, p value"] <- fmt_p(svychisq(~residence + trimester, d)$p.value)

save_numbers(numbers, "numbers_02_models", "Numbers in the text: prevalence and models")
