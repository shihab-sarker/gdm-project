# 01_data.R
# Reads the raw files of both surveys, makes the variables, selects the study sample and
# describes the women: Fig. 1 and Table 1.
# Results in data/processed/: women_2022.rds and women_2017.rds (one row for every woman
# interviewed), adults.rds (women and men with a glucose value), bootstrap_weights.rds.
#
# Files of each survey: IR (women interviewed) and PR (household members, with the glucose test).

source(here::here("analysis", "00_setup.R"))

# ---- 1. Read the files ----------------------------------------------------------------------

read_file <- function(folder, file, vars) {
  haven::read_dta(file.path(folder, file), col_select = all_of(vars)) |> haven::zap_labels()
}

women_vars <- c("v001", "v002", "v003",              # cluster, household, line number
                "v005", "v021", "v022",              # sampling weight, cluster, stratum
                "v012", "v024", "v025", "v106",      # age, division, residence, education
                "v190", "v191",                      # wealth index: quintile and score
                "v213", "v214",                      # pregnant, completed months of pregnancy
                "v437", "v438",                      # weight and height
                "v026", "v191a")                     # type of place, wealth score within urban
                                                     # and rural areas (for 06_assumption_checks.R)
women_2022 <- read_file(folders$raw_2022, "BDIR81FL.DTA", women_vars)
women_2017 <- read_file(folders$raw_2017, "BDIR7RFL.DTA", women_vars)

members_2022 <- read_file(folders$raw_2022, "BDPR81FL.DTA", c(
  "hv001", "hv002", "hvidx",                         # cluster, household, line number
  "hv005", "hv104", "hv105",                         # household weight, sex, age
  "shbpbg",                                          # household selected for the glucose test
  "sb236",                                           # ever told that she has diabetes
  "sb240", "sb340",                                  # medication for diabetes: women, men
  "sb267", "sb267g",                                 # women: reading (mg/dL), released (mmol/L)
  "sb367", "sb367g",                                 # men: the same
  "sb263a", "sb263b", "sb263c",                      # fasted for 8 hours at visit 1, 2, 3
  "sb258d1", "sb258d2", "sb258d3",                   # day of each visit
  "sb261a", "sb261b", "sb261c",                      # time of the last meal
  "sb262a", "sb262b", "sb262c",                      # time of the last drink other than water
  "sb266d", "sb266t",                                # day and time of the glucose test
  "wbp19", "wbp24", "wbp25"))                        # medication for blood pressure, upper, lower

members_2017 <- read_file(folders$raw_2017, "BDPR7RFL.DTA", c(
  "hv001", "hv002", "hvidx", "hv005", "hv104", "hv105",
  "shelig",                                          # selected for the glucose test
  "sb326b", "sb327a",                                # told about diabetes, medication for it
  "sb334h", "sb335b"))                               # fasted for 8 hours, glucose (mmol/L x 10)

# ---- 2. Glucose test ------------------------------------------------------------------------

# 994-996 are not values: not present, refused, other
no_code <- function(x, codes = 994:996) replace(x, x %in% codes, NA)

# Clock time (hhmm) in hours. Other codes ("never", "does not know") are missing
hours <- function(time) {
  ifelse(time > 2359 | time %% 100 > 59, NA, time %/% 100 + time %% 100 / 60)
}

members_2022 <- mutate(members_2022,
  selected        = shbpbg %in% 1,
  known_diabetes  = sb236 %in% 1,
  medication      = sb240 %in% 1 | sb340 %in% 1,
  # Glucose in mmol/L on both scales (18 mg/dL = 1 mmol/L); first the women's, then the men's
  fpg_unconverted = no_code(coalesce(sb267, sb367)) / 18,
  fpg_released    = no_code(coalesce(sb267g, sb367g)),

  # The women were visited up to three times. Visit of the test: she had fasted, and it was the
  # day of the test. A few women have no such visit; for them it is the first fasted visit
  visit = case_when(sb263a == 1 & sb258d1 == sb266d ~ 1,
                    sb263b == 1 & sb258d2 == sb266d ~ 2,
                    sb263c == 1 & sb258d3 == sb266d ~ 3),
  tested_on_fast_day = !is.na(visit),
  visit  = coalesce(visit, case_when(sb263a == 1 ~ 1, sb263b == 1 ~ 2, sb263c == 1 ~ 3)),
  fasted = !is.na(visit),
  meal   = case_when(visit == 1 ~ sb261a, visit == 2 ~ sb261b, visit == 3 ~ sb261c),
  drink  = case_when(visit == 1 ~ sb262a, visit == 2 ~ sb262b, visit == 3 ~ sb262c),
  hours_since_meal = (hours(sb266t) - hours(meal)) %% 24,
  drank_within_8h  = ((hours(sb266t) - hours(drink)) %% 24 < 8) %in% TRUE,

  # Blood pressure of 140/90 mmHg or above, or medication for blood pressure
  hypertension = case_when(wbp19 == 1 | no_code(wbp24) >= 140 | no_code(wbp25) >= 90 ~ "Yes",
                           no_code(wbp24) < 140 & no_code(wbp25) < 90 ~ "No"))

# The 2017-18 file has only one glucose value, so both scales are the same
members_2017 <- mutate(members_2017,
  selected        = shelig %in% 1,
  known_diabetes  = sb326b %in% 1,
  medication      = sb327a %in% 1,
  fpg_unconverted = no_code(sb335b) / 10,
  fpg_released    = no_code(sb335b) / 10,
  fasted          = sb334h %in% 1)

# ---- 3. Variables of the women --------------------------------------------------------------

# GDM: 1 if glucose is 5.1-6.9 mmol/L, 0 if it is lower. Women with known diabetes or with
# 7.0 mmol/L or above are left out (missing)
gdm <- function(fpg, known_diabetes) {
  ifelse(known_diabetes | fpg >= diabetes_from, NA, as.numeric(fpg >= gdm_from))
}

make_variables <- function(women, members) {
  women <- women |>
    left_join(members, by = c("v001" = "hv001", "v002" = "hv002", "v003" = "hvidx"),
              relationship = "one-to-one") |>
    mutate(
      cluster = v021, stratum = v022, weight = v005 / 1e6, household_weight = hv005 / 1e6,
      gdm_unconverted = gdm(fpg_unconverted, known_diabetes),
      gdm_released    = gdm(fpg_released, known_diabetes),

      pregnant  = v213 == 1,
      age       = v012,
      age_group = cut(age, c(0, 25, Inf), right = FALSE, labels = c("18-24", "25 or older")),
      education = case_when(v106 %in% 0:1 ~ "Primary or below", v106 == 2 ~ "Secondary",
                            v106 == 3 ~ "Higher") |>
        factor(levels = c("Primary or below", "Secondary", "Higher")),
      residence = factor(ifelse(v025 == 1, "Urban", "Rural"), levels = c("Rural", "Urban")),
      division  = factor(v024),
      month     = v214,                                 # completed months of pregnancy
      trimester = cut(month, c(0, 3, 6, Inf), labels = c("First", "Second", "Third")),
      weeks     = (month + 0.5) * 4.345,                # middle of the month, in weeks

      # BMI before pregnancy: the measured weight minus 3 kg, and minus 0.5 kg more for each
      # week after week 20 (Mazumder et al. 2022)
      kg           = no_code(v437, 9994:9999) / 10,
      height       = no_code(v438, 9994:9999) / 1000,
      bmi          = (kg - 3 - 0.5 * pmax(weeks - 20, 0)) / height^2,
      bmi_measured = kg / height^2,

      # Wealth score, and the national wealth quintiles in three groups (sensitivity analysis S12)
      wealth_score    = v191,
      wealth_national = cut(v190, c(0, 2, 3, 5), labels = c("Lowest", "Middle", "Highest")),

      # Used only in 06_assumption_checks.R: the 23 strata of the survey report (city corporations,
      # other urban and rural areas of each division), wealth score within urban and rural areas
      report_stratum = interaction(v024, cut(v026, c(-1, 0, 2, 3)), drop = TRUE),
      wealth_area    = v191a,

      # Study sample
      in_sample = pregnant & selected & age >= 18 & !is.na(fpg_released) & fasted)

  # Wealth tertiles: three groups of similar size in the study sample
  cuts <- quantile(women$wealth_score[women$in_sample], c(1/3, 2/3))
  women |>
    mutate(wealth = cut(wealth_score, c(-Inf, cuts, Inf),
                        labels = c("Lowest", "Middle", "Highest"))) |>
    select(in_sample, cluster, stratum, weight, household_weight, pregnant, selected,
           known_diabetes, fasted, starts_with("fpg_"), starts_with("gdm_"), age, age_group,
           education, residence, division, report_stratum, month, trimester, weeks, bmi,
           bmi_measured, starts_with("wealth"), any_of(c(
             "tested_on_fast_day", "hours_since_meal", "drank_within_8h", "hypertension"))) |>
    arrange(!in_sample)      # the study sample first; the bootstrap draws depend on this order
}
women_2022 <- make_variables(women_2022, members_2022)
women_2017 <- make_variables(women_2017, members_2017)

# Women and men aged 18 or older with a glucose value, for the comparison of the two surveys
adults <- bind_rows("2022" = members_2022, "2017-18" = members_2017, .id = "survey") |>
  filter(selected, hv105 >= 18, hv105 < 95, !is.na(fpg_released)) |>
  transmute(survey, sex = ifelse(hv104 == 2, "Women", "Men"), weight = hv005 / 1e6, medication,
            fpg_unconverted, fpg_released)

# 1,000 bootstrap samples that follow the survey design (Rao and Wu 1988): in each stratum with
# n clusters, n - 1 clusters are drawn with replacement. Result: one row for each woman of the
# study sample, one column of weights for each bootstrap sample
set.seed(seed)
bootstrap <- as.svrepdesign(survey_design(women_2022), type = "subbootstrap", replicates = n_boot)
bootstrap_weights <- weights(subset(bootstrap, in_sample), "analysis")

saveRDS(women_2022, women_2022_file)
saveRDS(women_2017, women_2017_file)
saveRDS(adults, adults_file)
saveRDS(bootstrap_weights, bootstrap_file)

# ---- 4. Selection of the study sample (Fig. 1) ----------------------------------------------

count_women <- function(women) {
  p <- filter(women, pregnant, selected)                # pregnant women selected for the test
  s <- filter(women, in_sample)
  adult <- p$age >= 18
  valid <- adult & !is.na(p$fpg_released)
  high  <- function(fpg) sum(!s$known_diabetes & fpg >= diabetes_from)
  c("Women interviewed" = nrow(women),
    "Pregnant women" = sum(women$pregnant),
    "Pregnant women selected for the glucose test" = nrow(p),
    "Left out: younger than 18 years" = sum(!adult),
    "Left out: no valid glucose value" = sum(adult & !valid),
    "Left out: fasted less than 8 hours" = sum(valid & !p$fasted),
    "Study sample" = nrow(s),
    "Left out: known diabetes" = sum(s$known_diabetes),
    "Left out: 7.0 mmol/L or above, unconverted scale" = high(s$fpg_unconverted),
    "Left out: 7.0 mmol/L or above, released scale" = high(s$fpg_released),
    "Analysed, unconverted scale" = sum(!is.na(s$gdm_unconverted)),
    "Analysed, released scale" = sum(!is.na(s$gdm_released)))
}
n      <- count_women(women_2022)
n_2017 <- count_women(women_2017)

save_table(data.frame(Step = names(n), "BDHS 2022" = num(n), "BDHS 2017-18" = num(n_2017),
                      check.names = FALSE),
           "sample_selection", "Selection of the study sample (number of women)")

# The raw files are the right ones if these numbers are the same as in the paper
stopifnot(n[c(1, 2, 3, 7)]      == c(30078, 1719, 318, 276),
          n_2017[c(1, 2, 3, 7)] == c(20127, 1129, 316, 262))

# Text in the boxes of the flow chart: the women who stay (left) and who are left out (right)
count <- function(label, n, sep = " ") paste0(label, sep, "(n = ", num(n), ")")
left <- c(
  count("Women interviewed", n[[1]], "\n"),
  count("Pregnant women", n[[2]], "\n"),
  count("Selected for glucose testing", n[[3]], "\n"),
  count("Adults with a valid glucose value", n[[7]], "\n"),
  paste("Included in the analysis", count("Unconverted scale", n[[11]]),
        count("Released scale", n[[12]]), sep = "\n"))
right <- c(
  count("Not pregnant", n[[1]] - n[[2]]),
  count("Not selected for testing", n[[2]] - n[[3]]),
  paste(count("Younger than 18 years", n[[4]]),
        count("No valid glucose value", n[[5]]), sep = "\n"),
  paste(count("Known diabetes", n[[8]]),
        count("FPG \u2265 7.0 mmol/L, unconverted", n[[9]]),
        count("FPG \u2265 7.0 mmol/L, released", n[[10]]), sep = "\n"))

# Height of the boxes in lines of text (one line = 0.2 inches)
box_height   <- function(text) 1.2 * lengths(strsplit(text, "\n")) + 0.8
height_left  <- box_height(left)
height_right <- box_height(right)
top    <- -c(0, cumsum(height_left[1:4] + height_right + 1))
bottom <- top - height_left
middle <- (bottom[1:4] + top[2:5]) / 2                   # between two boxes on the left

draw_flow_chart <- function() {
  par(mar = c(0, 0, 0, 0))
  plot.new()
  plot.window(c(0, 9), c(min(bottom) - 0.2, 0.2), xaxs = "i", yaxs = "i")
  rect(0.05, bottom, 3.65, top)
  text(1.85, (top + bottom) / 2, left)
  rect(5.05, middle - height_right / 2, 8.95, middle + height_right / 2)
  text(7, middle, right)
  # Arrows with a filled head: down to the next box, and to the box on the right
  segments(1.85, bottom[1:4], 1.85, top[2:5])
  segments(1.85, middle, 5.05, middle)
  for (i in 1:4) {
    polygon(c(1.79, 1.91, 1.85), top[i + 1] + c(0.7, 0.7, 0), col = "black", border = NA)
    polygon(c(4.91, 4.91, 5.05), middle[i] + c(0.3, -0.3, 0), col = "black", border = NA)
  }
}
save_figure(draw_flow_chart, "figure1", height = 0.2 * (0.4 - min(bottom)))

# ---- 5. Characteristics of the women by household wealth (Table 1) --------------------------

# The women analysed on the released scale, all together and in each wealth tertile
d      <- women_on_scale(survey_design(women_2022), "released")
groups <- c(list(d), lapply(levels(women_2022$wealth), function(g) subset(d, wealth == g)))

# Number and weighted percentage of women in each category of a variable, and the p value of
# Pearson's chi-square test with the Rao-Scott correction
table1_category <- function(var) {
  f <- reformulate(var)
  cells <- sapply(groups, function(g) {
    n_percent(xtabs(f, g$variables), 100 * prop.table(svytable(f, g)))
  })
  p <- svychisq(reformulate(c(var, "wealth")), d)$p.value
  data.frame(cells, first_row(fmt_p(p), nrow(cells)))
}
# Weighted mean and standard deviation of BMI, and the p value of the Wald test
bmi <- sapply(groups, function(g) {
  paste0(num(coef(svymean(~bmi, g)), 1), " (", num(sqrt(coef(svyvar(~bmi, g))), 1), ")")
})
p_bmi <- regTermTest(svyglm(bmi ~ wealth, d), ~wealth)$p

vars   <- c("age_group", "education", "residence", "trimester")
values <- rbind(do.call(rbind, lapply(vars, table1_category)), c(bmi, fmt_p(p_bmi)))
group_names   <- c("All women", paste("Household wealth tertile:", levels(women_2022$wealth)))
names(values) <- c(paste0(group_names, " (n = ", sapply(groups, nrow), ")"), "p value")
table1 <- cbind(table_rows(women_2022, c(vars, "bmi"), unit = "Mean (SD)")[1:2], values)
save_table(table1, "table1",
           "Table 1. Characteristics of the pregnant women by household wealth tertile, BDHS 2022")

# ---- 6. Numbers in the text -----------------------------------------------------------------

# Is the released value of every woman tested her reading x 1.11 / 18, rounded to one decimal?
tested <- filter(members_2022, !is.na(no_code(sb267)), !is.na(no_code(sb267g)))
same   <- abs(tested$sb267 * config$glucose$factor / 18 - tested$sb267g) <= 0.0501
save_numbers(c("Women with a reading and a released value" = num(nrow(tested)),
               "Released value = reading x 1.11 / 18" = num(sum(same))),
             "numbers_01_data", "Numbers in the text")
