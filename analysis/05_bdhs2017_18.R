# 05_bdhs2017_18.R
# Comparison with the BDHS 2017-18, with the same definitions and methods (Table S1). That survey
# has one glucose value; the 2022 survey is shown on both scales. Needs the files of 01_data.R.

source(here::here("analysis", "00_setup.R"))
adults <- readRDS(adults_file)

percent_ci <- function(d) with(gdm_percent(d), fmt_ci(percent, low, high, 1))

# Median and quartiles of fasting glucose
median_iqr <- function(d, fpg) {
  q <- num(coef(svyquantile(reformulate(fpg), d, c(0.25, 0.5, 0.75), ci = FALSE)), 1)
  paste0(q[2], " (", q[1], "-", q[3], ")")
}

# One column of the table: all values of one survey on one glucose scale
survey_column <- function(women, survey_name, scale) {
  design <- survey_design(women)
  fpg    <- paste0("fpg_", scale)

  # Pregnant women of the study sample
  d  <- women_on_scale(design, scale)
  pr <- ratios(fit_poisson(d))
  pr_ci <- function(t) with(pr[pr$term == t, ], fmt_ci(ratio, low, high))

  # Women who were not pregnant, in the same range of ages and with the same glucose test
  ages  <- range(women$age[women$in_sample])
  other <- subset(design, !pregnant & selected & fasted & !is.na(fpg_released) &
                    age >= ages[1] & age <= ages[2])

  # All women and all men aged 18 or older with a glucose value. Diabetes: 7.0 mmol/L or above,
  # or medication for diabetes
  all_adults <- function(which_sex) {
    a <- filter(adults, survey == survey_name, sex == which_sex)
    c(num(nrow(a)),
      num(100 * weighted.mean(a[[fpg]] >= diabetes_from | a$medication, a$weight), 1),
      num(weighted.mean(a[[fpg]], a$weight), 2))
  }

  c(num(nrow(d)), percent_ci(d),
    sapply(c("First", "Second", "Third"), function(t) percent_ci(subset(d, trimester == t))),
    pr_ci("residenceUrban"), pr_ci("wealthHighest"), median_iqr(subset(design, in_sample), fpg),
    num(nrow(other)), median_iqr(other, fpg),
    all_adults("Women"), all_adults("Men"))
}

women_2022 <- readRDS(women_2022_file)
women_2017 <- readRDS(women_2017_file)
tableS1 <- data.frame(
  Group = c(first_row("Pregnant women", 8), first_row("Non-pregnant women of the same ages", 2),
            first_row("All women", 3), first_row("All men", 3)),
  Measure = c("Number of women", "GDM, % (95% CI)", "GDM in the first trimester, % (95% CI)",
              "GDM in the second trimester, % (95% CI)", "GDM in the third trimester, % (95% CI)",
              "Adjusted PR, urban vs rural (95% CI)",
              "Adjusted PR, highest vs lowest wealth (95% CI)", "Median FPG (IQR), mmol/L",
              "Number of women", "Median FPG (IQR), mmol/L",
              "Number of women", "Diabetes, %", "Mean FPG, mmol/L",
              "Number of men", "Diabetes, %", "Mean FPG, mmol/L"),
  "BDHS 2017-18" = survey_column(women_2017, "2017-18", "released"),
  "BDHS 2022: Unconverted scale" = survey_column(women_2022, "2022", "unconverted"),
  "BDHS 2022: Released scale" = survey_column(women_2022, "2022", "released"),
  check.names = FALSE)
save_table(tableS1, "tableS1", paste("Table S1. Fasting plasma glucose (FPG), gestational diabetes",
                                     "mellitus (GDM) and diabetes in the 2017-18 and 2022 BDHS"))
