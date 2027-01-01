# 00_setup.R
# Reads the settings and defines the labels and the short functions that several scripts use.
# Every script reads this file first. here() finds the project folder (the folder with the
# file gdm-project.Rproj), so all paths are right on every computer.

library(dplyr)      # data handling
library(survey)     # survey-weighted estimates, tests and models

# ---- Settings (config/config.yml) -----------------------------------------------------------

config     <- yaml::read_yaml(here::here("config", "config.yml"))
folders    <- lapply(config$folders, here::here)      # full paths
covariates <- config$analysis$covariates
n_boot     <- config$analysis$bootstrap
seed       <- config$analysis$seed
gdm_from      <- config$glucose$gdm                   # 5.1 mmol/L
diabetes_from <- config$glucose$diabetes              # 7.0 mmol/L

for (folder in folders[c("processed", "tables", "figures")]) {
  dir.create(folder, showWarnings = FALSE, recursive = TRUE)
}
# Files made by 01_data.R
women_2022_file <- file.path(folders$processed, "women_2022.rds")
women_2017_file <- file.path(folders$processed, "women_2017.rds")
adults_file     <- file.path(folders$processed, "adults.rds")
bootstrap_file  <- file.path(folders$processed, "bootstrap_weights.rds")

options(survey.lonely.psu = "adjust")                 # strata with a single cluster

# ---- Labels ---------------------------------------------------------------------------------

# The two glucose scales. Every analysis is done on both
scales <- c(unconverted = "Unconverted scale",        # reading of the analyser / 18
            released    = "Released scale")           # reading of the analyser x 1.11 / 18

var_labels <- c(age_group = "Age (years)",
                education = "Education",
                residence = "Place of residence",
                wealth    = "Household wealth",
                trimester = "Trimester of pregnancy",
                bmi       = "Pre-pregnancy BMI (kg/m2)")

# ---- Survey design, percentages and models --------------------------------------------------

# Survey design: clusters in strata, with the sampling weights. It is always built with all
# women of the survey. The study sample is a subset of it, so that the standard errors are right
survey_design <- function(women) {
  svydesign(ids = ~cluster, strata = ~stratum, weights = ~weight, data = women)
}

# The same analysis for both glucose scales: f("unconverted") and f("released")
on_both_scales <- function(f) sapply(names(scales), f, simplify = FALSE)

# The women analysed on one glucose scale, as a survey design. Their glucose on this scale is
# fpg (mmol/L), and gdm is 1 for a woman with GDM and 0 for a woman without
women_on_scale <- function(design, scale) {
  design$variables$fpg <- design$variables[[paste0("fpg_", scale)]]
  design$variables$gdm <- design$variables[[paste0("gdm_", scale)]]
  subset(design, in_sample & !is.na(gdm))
}

# Percentage of women with GDM and its 95% CI (logit scale). There is no CI if all women have
# GDM or if they live in too few clusters
gdm_percent <- function(design) {
  gdm <- design$variables$gdm
  est <- svyciprop(~gdm, design, method = "logit")
  ci  <- as.numeric(confint(est))
  if (all(gdm == 1) || any(!is.finite(ci))) ci <- c(NA, NA)
  data.frame(n = length(gdm), cases = sum(gdm), percent = 100 * as.numeric(est),
             low = 100 * ci[1], high = 100 * ci[2])
}

# Poisson model of GDM, equation (1) of the paper: exp(coefficient) is a prevalence ratio.
# Logistic model: exp(coefficient) is an odds ratio
fit_poisson <- function(design, vars = covariates) {
  svyglm(reformulate(vars, "gdm"), design, family = quasipoisson())
}
fit_logistic <- function(design, vars = covariates) {
  svyglm(reformulate(vars, "gdm"), design, family = quasibinomial())
}

# Ratios of a model with 95% CIs and p values. The degrees of freedom are the number of clusters
# minus the number of strata
ratios <- function(model) {
  df <- degf(model$survey.design)
  ci <- confint(model, ddf = df)
  p  <- summary(model, df.resid = df)$coefficients[, 4]
  data.frame(term = names(coef(model)), ratio = exp(coef(model)), low = exp(ci[, 1]),
             high = exp(ci[, 2]), p = p, row.names = NULL)[-1, ]
}

# Goodness of fit of the logistic model (Archer and Lemeshow 2006): p value. The women are put in
# 10 groups by their predicted probability of GDM. Is the mean difference between GDM and this
# probability zero in every group? The survey design has the analysed women only
goodness_of_fit <- function(design, groups = 10) {
  data   <- design$variables
  data$p <- as.numeric(fitted(fit_logistic(design)))
  data   <- data[order(data$p), ]
  data$group <- factor(pmin(ceiling(groups * cumsum(data$weight) / sum(data$weight)), groups))
  m    <- svyglm(gdm - p ~ 0 + group, survey_design(data))
  wald <- sum(coef(m) * solve(vcov(m), coef(m)))
  df   <- degf(m$survey.design)
  df2  <- df - groups + 2
  pf(df2 / (df * groups) * wald, groups - 1, df2, lower.tail = FALSE)
}

# Leaves out each woman in turn and fits the logistic model again. Result: the change of the
# coefficients, one column for each woman
leave_one_out <- function(model) {
  X <- model.matrix(model)
  w <- weights(model$survey.design)
  sapply(seq_len(nrow(X)), function(i) {
    coef(model) - glm.fit(X[-i, ], model$y[-i], w[-i], family = quasibinomial())$coefficients
  })
}

# ---- Wealth-related inequality, equations (2) and (3) of the paper --------------------------

# Rank of each woman by wealth, from 0 (poorest) to 1 (wealthiest): the weighted share of the
# women who are poorer, plus half of the share of the women with the same wealth score
wealth_rank <- function(score, w) {
  group <- factor(score)
  share <- tapply(w, group, sum) / sum(w)
  as.numeric((cumsum(share) - share / 2)[group])
}

# Relative concentration index C, and the Erreygers index E = 4 x prevalence x C
concentration_index <- function(y, rank, w) {
  2 / weighted.mean(y, w) * weighted.mean(y * rank, w) - 1
}
erreygers_index <- function(y, rank, w) 4 * weighted.mean(y, w) * concentration_index(y, rank, w)

# Decomposition of the Erreygers index. Contribution of a factor: 4 x its coefficient in a
# weighted linear regression of GDM x its mean x its concentration index. The rest is unexplained
decompose <- function(data, w, vars = config$analysis$decomposition) {
  X     <- model.matrix(reformulate(vars), data)
  rank  <- wealth_rank(data$wealth_score, w)
  coefs <- lm.wfit(X, data$gdm, w)$coefficients
  parts <- sapply(colnames(X)[-1], function(k) {
    4 * coefs[[k]] * weighted.mean(X[, k], w) * concentration_index(X[, k], rank, w)
  })
  total <- erreygers_index(data$gdm, rank, w)
  c(total = total, parts, unexplained = total - sum(parts))
}

# Estimate and 95% CI from the bootstrap: x has the value in the sample first, then the value
# in every bootstrap sample. The CI goes from the 2.5th to the 97.5th percentile
bootstrap_ci <- function(x) {
  data.frame(est = x[[1]], low = quantile(x[-1], 0.025)[[1]], high = quantile(x[-1], 0.975)[[1]])
}

# ---- Tables and figures ---------------------------------------------------------------------

# Text for the tables: 1,719; "1.95 (1.34-2.86)"; "-0.008 to 0.298"; "148 (57.5)"; p values
num <- function(x, digits = 0) {
  formatC(round(x, digits) + 0, format = "f", digits = digits, big.mark = ",")   # + 0: no "-0.00"
}
fmt_limits <- function(low, high, digits = 2) {
  ifelse(is.na(low), "", paste0(num(low, digits), ifelse(low < 0, " to ", "-"), num(high, digits)))
}
fmt_ci <- function(est, low, high, digits = 2) {
  paste0(num(est, digits), ifelse(is.na(low), "", paste0(" (", fmt_limits(low, high, digits), ")")))
}
n_percent <- function(n, percent) paste0(n, " (", num(percent, 1), ")")
fmt_p <- function(p) ifelse(p < 0.001, "<0.001", num(p, 3))

# A text that stands only in the first of n rows
first_row <- function(text, n) c(text, rep("", n - 1))

# The first columns of a table: one row for each category of the variables. term is the name of
# the category in a model
table_rows <- function(data, vars, unit = "Per unit") {
  bind_rows(lapply(vars, function(v) {
    is_factor <- is.factor(data[[v]])
    category  <- if (is_factor) levels(data[[v]]) else unit
    data.frame(Characteristic = first_row(var_labels[[v]], length(category)), Category = category,
               variable = v, term = if (is_factor) paste0(v, category) else v)
  }))
}

# Prints a table in the terminal. If the first column has empty cells, its names become headings
# with their rows below. Long names are written on several lines, so that the table is not too wide
print_table <- function(table, title) {
  m <- as.matrix(mutate(table, across(everything(), as.character)))
  if (any(m[, 1] == "")) {
    m <- do.call(rbind, lapply(seq_len(nrow(m)), function(i) {
      row <- c(paste0("  ", m[i, 2]), m[i, -(1:2)])
      if (m[i, 1] == "") row else rbind(c(m[i, 1], rep("", length(row) - 1)), row)
    }))
    colnames(m) <- names(table)[-1]
  }
  row_names <- m[, 1]
  m <- m[, -1, drop = FALSE]

  # Names of the columns. A column is as wide as its longest value or the longest word of its name
  words  <- strsplit(colnames(m), " ")
  width  <- pmax(apply(nchar(m), 2, max), sapply(words, function(w) max(nchar(w))), 7)
  parts  <- strsplit(gsub("(: )|( (?=\\())", "\\1\n", colnames(m), perl = TRUE), "\n")
  header <- Map(function(part, w) strwrap(part, w + 1), parts, width)
  height <- max(lengths(header))
  header <- sapply(header, function(h) c(rep("", height - length(h)), h))

  # Names of the rows, on several lines if the table is wider than the window
  room <- max(getOption("width") - sum(width + 1) - 1, 28)
  rows <- lapply(row_names, function(r) {
    indent <- nchar(r) - nchar(trimws(r))
    if (nchar(r) > room) strwrap(r, room + 1, indent = indent, exdent = indent + 2) else r
  })
  m    <- m[rep(seq_along(rows), lengths(rows)), , drop = FALSE]
  m[duplicated(rep(seq_along(rows), lengths(rows))), ] <- ""

  m <- rbind(matrix(header, nrow = height), strrep("-", width), m)
  dimnames(m) <- list(c(rep("", height), strrep("-", max(nchar(unlist(rows)))), unlist(rows)),
                      rep("", ncol(m)))
  cat("\n", title, "\n", sep = "")
  print(m, quote = FALSE, right = FALSE, max = 1e5)
}

# Prints a table in the terminal and saves it as a csv file
save_table <- function(table, name, title) {
  print_table(table, title)
  write.csv(table, file.path(folders$tables, paste0(name, ".csv")), row.names = FALSE)
  message("saved: ", config$folders$tables, "/", name, ".csv")
}
# The same for the numbers that stand only in the text of the paper (a named vector)
save_numbers <- function(x, name, title) {
  save_table(data.frame(Number = names(x), Value = unname(x)), name, title)
}

# Saves a figure as pdf and png. draw() is a function that draws it
save_figure <- function(draw, name, height) {
  fig  <- config$figure
  file <- file.path(folders$figures, name)
  cairo_pdf(paste0(file, ".pdf"), width = fig$width, height = height, family = fig$font)
  draw()
  dev.off()
  png(paste0(file, ".png"), width = fig$width, height = height, units = "in", res = fig$dpi,
      type = "cairo", family = fig$font)
  draw()
  dev.off()
  message("saved: ", config$folders$figures, "/", name, ".pdf and .png")
}
