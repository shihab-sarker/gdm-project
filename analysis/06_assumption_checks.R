# 06_assumption_checks.R
# Checks of the assumptions of every method, on both glucose scales. The tables and figures of the
# paper do not need this script; the study guide explains the checks. In the tests, a large p value
# means that the assumption holds. Needs the files made by 01_data.R and the raw files.

source(here::here("analysis", "00_setup.R"))
women   <- readRDS(women_2022_file) |>
  mutate(row = row_number(),                            # the study sample has the first rows
         month9 = pmin(month, 9))                       # 9 or more months, as in Table S2
sample  <- filter(women, in_sample)
boot    <- cbind(sample$weight, readRDS(bootstrap_file))  # first column: the sampling weights
design  <- survey_design(women)
designs <- on_both_scales(function(scale) women_on_scale(design, scale))

# ---- Functions ------------------------------------------------------------------------------

checks <- data.frame()
method <- ""
start_method <- function(name) {
  method <<- name
  cat("\n", name, "\n", sep = "")
}
# Prints the result of a check and keeps it: one value for each scale, or one for both
add <- function(check, unconverted = "", released = "", both = "") {
  result   <- paste(Filter(nzchar, c(unconverted, released, both)), collapse = " | ")
  one_line <- nchar(check) + nchar(result) + 4 <= getOption("width")
  cat("  ", check, if (one_line) ": " else "\n      ", result, "\n", sep = "")
  checks <<- rbind(checks, data.frame(Method = method, Check = check,
                                      Unconverted = as.character(unconverted),
                                      Released = as.character(released), Both = as.character(both)))
}
# The same check on each scale: f(d, scale) gives the result for the women d of one scale
add_scales <- function(check, f) {
  add(check, f(designs$unconverted, "unconverted"), f(designs$released, "released"))
}

urban      <- "residenceUrban"
highest    <- "wealthHighest"
listed     <- function(x, digits = 2) paste(num(x, digits), collapse = ", ")
from_to    <- function(x, digits = 2) paste(num(min(x), digits), "to", num(max(x), digits))
percent_ci <- function(d) with(gdm_percent(d), fmt_ci(percent, low, high, 1))
ratio_of   <- function(model, t) with(filter(ratios(model), term == t), fmt_ci(ratio, low, high))
skewness   <- function(x) mean((x - mean(x))^3) / sd(x)^3

# The women of one scale after a change of the data of all women
changed <- function(data, scale) women_on_scale(survey_design(data), scale)

# Wald test that the coefficients of some terms are zero, and the same for terms that are added
# to a model
p_wald  <- function(model, terms) as.numeric(regTermTest(model, reformulate(terms))$p)
p_added <- function(d, terms, vars = covariates, fit = fit_poisson) {
  p_wald(fit(d, c(vars, terms)), terms)
}
# Link test (Pregibon 1980): the square of the linear predictor should add nothing to the model
link_test <- function(model, fit) {
  d <- update(model$survey.design, eta = model$linear.predictors, eta2 = (eta - mean(eta))^2)
  p_wald(fit(d, c("eta", "eta2")), "eta2")
}

cat("\nResults: unconverted scale | released scale, or one value for both\n")

# ---- 1. Sample and weights ------------------------------------------------------------------

start_method("Sample and weights")
members <- haven::read_dta(file.path(folders$raw_2022, "BDPR81FL.DTA"), col_select = c(
  "hv001", "hv002", "shbpbg",                        # cluster, household, selected for the test
  "sb267", "sb267g", "sb367", "sb367g")) |>          # reading and released value: women, men
  haven::zap_labels()
households <- distinct(members, hv001, hv002, shbpbg)
selected   <- table(tapply(households$shbpbg == 1, households$hv001, sum))
add("Clusters with 8, 7 and 6 households selected for the glucose test",
    both = paste(selected[c("8", "7", "6")], collapse = ", "))
add_scales("GDM with the weight of the household, %", function(d, scale) {
  percent_ci(changed(mutate(women, weight = household_weight), scale))
})
add("Smallest and largest weight; largest share of the total weight, %",
    both = paste0(from_to(sample$weight), "; ",
                  num(100 * max(sample$weight) / sum(sample$weight), 1)))

# DuMouchel and Duncan (1983): in the model without weights, the weight and its products with
# the variables should add nothing
no_weights <- mutate(women, w = weight, weight = 1)
add_scales("DuMouchel-Duncan test of the weights, p", function(d, scale) {
  num(p_added(changed(no_weights, scale), c("w", paste0(covariates, ":w"))), 3)
})
add_scales("PR for urban residence without weights", function(d, scale) {
  ratio_of(fit_poisson(changed(no_weights, scale)), urban)
})

# Women selected for the test who have no glucose value
eligible <- subset(design, pregnant & selected & age >= 18) |>
  update(no_value = is.na(fpg_released))
n <- table(eligible$variables$residence, eligible$variables$no_value)
add("Women without a glucose value: urban, rural; p of the difference",
    both = paste0(n["Urban", 2], " of ", sum(n["Urban", ]), ", ",
                  n["Rural", 2], " of ", sum(n["Rural", ]), "; ",
                  num(svychisq(~residence + no_value, eligible)$p.value, 3)))
add_scales("GDM if none or all of these women had it, %", function(d, scale) {
  percent_if <- function(value) {
    d <- eligible
    d$variables$gdm <- ifelse(d$variables$no_value, value, d$variables[[paste0("gdm_", scale)]])
    gdm_percent(subset(d, !is.na(gdm)))$percent
  }
  from_to(c(percent_if(0), percent_if(1)), 1)
})

# ---- 2. Standard errors ---------------------------------------------------------------------

start_method("Standard errors")
fewest_clusters <- function(data) min(tapply(data$cluster, data$stratum, n_distinct))
add("Fewest clusters in a stratum: survey, study sample",
    both = paste(fewest_clusters(women), fewest_clusters(sample), sep = ", "))
add_scales("GDM with the 23 strata of the survey report, %", function(d, scale) {
  percent_ci(changed(mutate(women, stratum = report_stratum), scale))
})
add_scales("Largest change if the design had only the study sample, %", function(d, scale) {
  se <- function(d) c(SE(svymean(~gdm, d)), SE(fit_logistic(d)))
  num(100 * max(abs(se(d) / se(changed(sample, scale)) - 1)), 1)
})
add_scales("Clusters; degrees of freedom", function(d, scale) {
  paste(n_distinct(d$variables$cluster), degf(d), sep = "; ")
})
add_scales("Design effect: total, weights, clusters; effective sample size", function(d, scale) {
  total <- as.numeric(deff(svymean(~gdm, d, deff = "replace")))
  w     <- weights(d)
  kish  <- length(w) * sum(w^2) / sum(w)^2
  paste0(listed(c(total, kish, total / kish)), "; ", num(length(w) / total))
})
# Are women of the same cluster alike? Intraclass correlation from an analysis of variance
add_scales("Intraclass correlation; clusters with two or more women", function(d, scale) {
  ms <- anova(lm(gdm ~ factor(cluster), d$variables))[["Mean Sq"]]
  n  <- table(d$variables$cluster)
  n0 <- (sum(n) - sum(n^2) / sum(n)) / (length(n) - 1)
  paste0(num((ms[1] - ms[2]) / (ms[1] + (n0 - 1) * ms[2]), 2), "; ", sum(n > 1))
})
add("Women of the study sample for each cluster",
    both = num(nrow(sample) / n_distinct(sample$cluster), 1))

# ---- 3. Confidence intervals, tests and means -----------------------------------------------

start_method("Confidence intervals, tests and means")
# Largest difference between the limits of six methods for the CI, in percentage points
ci_methods <- function(d) {
  limits <- sapply(c("logit", "likelihood", "asin", "beta", "mean"), function(method) {
    confint(svyciprop(~gdm, d, method = method))
  })
  b <- apply(boot[d$variables$row, -1], 2, weighted.mean, x = d$variables$gdm)
  limits <- cbind(limits, quantile(b, c(0.025, 0.975)))
  100 * max(apply(limits, 1, function(x) diff(range(x))))
}
add_scales("Largest difference between six CIs of GDM (points): all women, by trimester",
  function(d, scale) {
    by_trimester <- sapply(levels(sample$trimester), function(t) {
      ci_methods(subset(d, trimester == t))
    })
    listed(c(ci_methods(d), max(by_trimester)), 1)
  })
add_scales("Residence and GDM, p: ordinary chi-square test, with Rao-Scott correction",
  function(d, scale) {
    ordinary <- chisq.test(d$variables$residence, d$variables$gdm, correct = FALSE)$p.value
    p <- signif(c(ordinary, svychisq(~residence + gdm, d)$p.value), 2)
    paste(format(p, scientific = FALSE, drop0trailing = TRUE, trim = TRUE), collapse = ", ")
  })
fewest_expected <- function(d, vars, by) {
  min(sapply(vars, function(v) min(chisq.test(d$variables[[v]], d$variables[[by]])$expected)))
}
vars <- c("age_group", "education", "residence", "trimester")
add("Smallest expected number of women in Tables 1 and 2",
    both = num(min(fewest_expected(designs$released, vars, "wealth"),
                   sapply(designs, fewest_expected, vars = c(vars, "wealth"), by = "gdm"))))

# Mean BMI in the middle and highest wealth tertile minus the mean in the lowest (Table 1)
d <- designs$released
differences <- apply(boot[d$variables$row, -1], 2, function(w) {
  coef(lm(bmi ~ wealth, d$variables, weights = w))[-1]
})
add("BMI between the tertiles: bootstrap SE divided by design-based SE",
    both = from_to(apply(differences, 1, sd) / SE(svyglm(bmi ~ wealth, d))[-1]))

# ---- 4. Poisson model -----------------------------------------------------------------------

start_method("Poisson model")
poisson_models <- lapply(designs, fit_poisson)
add_scales("Dispersion (1 for a Poisson count)", function(d, scale) {
  m <- poisson_models[[scale]]
  w <- weights(d) / mean(weights(d))
  num(sum(w * (m$y - fitted(m))^2 / fitted(m)) / (length(m$y) - length(coef(m))), 2)
})

# Coefficients of the model in each bootstrap sample
boot_coefs <- lapply(designs, function(d) {
  X <- model.matrix(reformulate(covariates), d$variables)
  apply(boot[d$variables$row, -1], 2, function(w) {
    glm.fit(X, d$variables$gdm, w, family = quasipoisson())$coefficients
  })
})
# Jackknife: the analysis is repeated without each cluster of the survey in turn. From the
# clusters outside the study sample, one woman each is enough
outside   <- filter(women, !cluster %in% sample$cluster) |> distinct(cluster, .keep_all = TRUE)
jackknife <- as.svrepdesign(survey_design(bind_rows(sample, outside)), type = "JKn")
add_scales("SE for urban residence: Poisson formula, robust, design, jackknife, bootstrap",
  function(d, scale) {
    data   <- mutate(d$variables, w = weight / mean(weight))
    models <- list(
      suppressWarnings(glm(reformulate(covariates, "gdm"), poisson(), data, weights = w)),
      fit_poisson(svydesign(~1, weights = ~weight, data = data)),
      poisson_models[[scale]],
      fit_poisson(women_on_scale(jackknife, scale)))
    listed(c(sapply(models, function(m) SE(m)[[urban]]), sd(boot_coefs[[scale]][urban, ])), 3)
  })

add_scales("Link test, p", function(d, scale) {
  num(link_test(poisson_models[[scale]], fit_poisson), 2)
})
add_scales("Highest predicted probability, %; women above 100%", function(d, scale) {
  p <- fitted(poisson_models[[scale]])
  paste(num(100 * max(p)), sum(p > 1), sep = "; ")
})
# Two other ways to get a PR. Log-binomial model: needs start values with all predictions below
# 100%. Logistic model: prediction if all women were in one group, divided by the other group
add_scales("PR from a log-binomial model: urban residence; highest wealth", function(d, scale) {
  first <- coef(poisson_models[[scale]])
  first[1] <- first[1] - 0.15
  m <- do.call(svyglm, list(reformulate(covariates, "gdm"), d, family = quasibinomial("log"),
                            start = first, maxit = 300, epsilon = 1e-7))
  paste(ratio_of(m, urban), ratio_of(m, highest), sep = "; ")
})
add_scales("PR from the logistic model: urban residence; highest wealth", function(d, scale) {
  m <- fit_logistic(d)
  percent_if <- function(variable, level) {
    data <- d$variables
    data[[variable]] <- factor(level, levels(data[[variable]]))
    weighted.mean(predict(m, data, type = "response"), weights(d))
  }
  num(c(percent_if("residence", "Urban") / percent_if("residence", "Rural"),
        percent_if("wealth", "Highest") / percent_if("wealth", "Lowest")), 2) |>
    paste(collapse = "; ")
})

# Is the line for BMI straight? Second term of a natural spline with three knots
k <- quantile(sample$bmi, c(0.1, 0.5, 0.9))
add_scales("Curve for BMI added, p", function(d, scale) {
  spline <- splines::ns(d$variables$bmi, knots = k[2], Boundary.knots = k[c(1, 3)])
  num(p_added(update(d, bmi_curve = spline[, 1]), "bmi_curve"), 2)
})
add_scales("Month of pregnancy added: p; PR for urban residence; PR for highest wealth",
  function(d, scale) {
    m <- fit_poisson(d, c(covariates, "month9"))
    paste(num(p_wald(m, "month9"), 2), ratio_of(m, urban), ratio_of(m, highest), sep = "; ")
  })
products <- c("residence:wealth", "residence:trimester", "wealth:trimester",
              "residence:age_group", "wealth:age_group", "residence:bmi", "wealth:bmi")
add_scales("Seven interactions: smallest p; residence and wealth, p", function(d, scale) {
  p <- sapply(products, function(x) p_added(d, x))
  paste(num(min(p), 2), num(p[[1]], 2), sep = "; ")
})
add_scales("Division added, p", function(d, scale) num(p_added(d, "division"), 3))
add_scales("PR for the third trimester without women 1-2 months pregnant", function(d, scale) {
  ratio_of(fit_poisson(subset(d, month >= 3)), "trimesterThird")
})
for (area in levels(sample$residence)) {
  add_scales(paste0(area, " women, lowest, middle and highest wealth: GDM, % (women)"),
    function(d, scale) {
      cells <- bind_rows(lapply(levels(sample$wealth), function(tertile) {
        gdm_percent(subset(d, residence == area & wealth == tertile))
      }))
      paste0(num(cells$percent, 1), " (", cells$n, ")", collapse = ", ")
    })
}

# ---- 5. Logistic model ----------------------------------------------------------------------

start_method("Logistic model")
logistic_models <- lapply(designs, fit_logistic)
add_scales("Women in the smaller outcome group for each coefficient", function(d, scale) {
  num(min(table(d$variables$gdm)) / (length(coef(logistic_models[[scale]])) - 1), 1)
})

# Survey-weighted VIF (Liao and Valliant 2012): variance of a coefficient, divided by the
# variance that it would have if its variable were not correlated with the other variables
add_scales("Largest survey-weighted VIF", function(d, scale) {
  m <- logistic_models[[scale]]
  X <- model.matrix(m)
  w <- m$weights                                     # sampling weight x p (1 - p)
  variance <- function(x) {
    vcov(svytotal(x * w * m$residuals / weights(d), d)) / sum(w * x^2)^2
  }
  num(max(sapply(2:ncol(X), function(k) {
    variance(lm.wfit(X[, -k], X[, k], w)$residuals) / variance(X[, k] - weighted.mean(X[, k], w))
  })), 2)
})
# Box and Tidwell (1962): x log(x) should add nothing to the line of x
add_scales("Box-Tidwell test, p: BMI; weeks of pregnancy", function(d, scale) {
  d    <- update(d, bmi_log = bmi * log(bmi), weeks_log = weeks * log(weeks))
  vars <- replace(covariates, covariates == "trimester", "weeks")
  paste(num(p_added(d, "bmi_log", vars, fit_logistic), 2),
        num(p_added(d, "weeks_log", vars, fit_logistic), 3), sep = "; ")
})
add_scales("Goodness of fit with 5, 6, 8, 10 and 12 groups, smallest p", function(d, scale) {
  num(min(sapply(c(5, 6, 8, 10, 12), goodness_of_fit, design = d)), 2)
})
add_scales("Smallest number of women in a category with or without GDM", function(d, scale) {
  min(sapply(setdiff(covariates, "bmi"), function(v) min(table(d$variables[[v]], d$variables$gdm))))
})

# Firth (1993): half of the log determinant of the information matrix is added to the
# log-likelihood. This removes most of the bias of a small sample
add_scales("OR for urban residence: Firth's method; main model", function(d, scale) {
  m <- logistic_models[[scale]]
  X <- model.matrix(m)
  minus_log_likelihood <- function(b) {
    p <- plogis(drop(X %*% b))
    information <- crossprod(X, weights(d) * p * (1 - p) * X)
    -sum(weights(d) * dbinom(m$y, 1, p, log = TRUE)) - determinant(information)$modulus / 2
  }
  firth <- optim(coef(m), minus_log_likelihood, method = "BFGS", control = list(reltol = 1e-12))
  listed(exp(c(firth$par[[urban]], coef(m)[[urban]])))
})
add_scales("Women with a Cook's distance above 3", function(d, scale) {
  m      <- logistic_models[[scale]]
  change <- leave_one_out(m)
  sum(sqrt(nrow(d) / length(coef(m)) * colSums(change * solve(vcov(m), change))) > 3)
})

# How well does the model predict? As fitted, and corrected with 1,000 bootstrap samples for the
# fact that it is tested on its own data (Harrell et al. 1996). The models have no weights
validation <- lapply(designs, function(d) {
  X   <- model.matrix(reformulate(covariates), d$variables)
  y   <- d$variables$gdm
  fit <- function(X, y) glm.fit(X, y, family = binomial())$coefficients
  measures <- function(b, X, y) {
    eta <- drop(X %*% b)
    c(AUC = (mean(rank(eta)[y == 1]) - (sum(y) + 1) / 2) / sum(y == 0),
      "calibration slope" = fit(cbind(1, eta), y)[[2]],
      "Brier score" = mean((y - plogis(eta))^2))
  }
  set.seed(seed)
  too_good <- replicate(n_boot, {
    i <- sample.int(length(y), replace = TRUE)
    b <- fit(X[i, ], y[i])
    measures(b, X[i, ], y[i]) - measures(b, X, y)
  })
  fitted <- measures(fit(X, y), X, y)
  cbind(fitted, fitted - rowMeans(too_good))
})
for (measure in rownames(validation$released)) {
  add(paste0("Prediction, ", measure, ": as fitted, corrected"),
      listed(validation$unconverted[measure, ], 3), listed(validation$released[measure, ], 3))
}

# ---- 6. Linear model of log glucose ---------------------------------------------------------

start_method("Linear model of log glucose (unconverted scale)")
fit_linear  <- function(d, vars = covariates, y = "log_fpg") svyglm(reformulate(vars, y), d)
no_diabetes <- subset(design, in_sample & !known_diabetes) |>
  update(fpg = fpg_unconverted, log_fpg = log(fpg))
ordinary    <- function(y) lm(reformulate(covariates, y), no_diabetes$variables, weights = weight)
model       <- fit_linear(no_diabetes)
residual    <- as.numeric(residuals(model, "response"))

shape <- function(x) paste(num(skewness(x), 2), num(shapiro.test(x)$p.value, 3), sep = "; ")
add("Residuals: skewness; p (Shapiro-Wilk test)", shape(residual))
add("The same without the logarithm", shape(residuals(ordinary("fpg"))))
squares <- fit_linear(update(no_diabetes, squared = residual^2), y = "squared")
add("Breusch-Pagan test of equal spread, p", num(p_wald(squares, covariates), 3))
add("SE for urban residence: design-based, ordinary",
    listed(c(SE(model)[[urban]], SE(ordinary("log_fpg"))[[urban]]), 3))
add("Link test, p", num(link_test(model, fit_linear), 2))

difference <- function(model, t) {                   # in percent, with its 95% CI
  with(filter(ratios(model), term == t),
       fmt_ci(100 * (ratio - 1), 100 * (low - 1), 100 * (high - 1), 1))
}
far     <- abs(residual / sd(residual)) > 3
without <- fit_linear(subset(no_diabetes, !far))
add("Women with a residual above 3 SD; without them, difference in %: urban; highest wealth",
    paste(sum(far), difference(without, urban), difference(without, highest), sep = "; "))
by_month <- fit_linear(no_diabetes, replace(covariates, covariates == "trimester", "month9"))
add("Change of glucose for each month of pregnancy, %", difference(by_month, "month9"))

# 5.3% is the difference between urban and rural women in the paper
add_scales("GDM in rural women, %: as measured, with 5.3% more glucose", function(d, scale) {
  rural <- filter(sample, !known_diabetes, residence == "Rural")
  listed(sapply(c(1, 1.053), function(times) {
    fpg <- times * rural[[paste0("fpg_", scale)]]
    100 * weighted.mean((fpg >= gdm_from)[fpg < diabetes_from], rural$weight[fpg < diabetes_from])
  }), 1)
})

# ---- 7. Concentration index -----------------------------------------------------------------

start_method("Concentration index")
# The index with each column of weights w
erreygers <- function(d, w = boot, score = "wealth_score") {
  apply(w[d$variables$row, ], 2, function(w) {
    erreygers_index(d$variables$gdm, wealth_rank(d$variables[[score]], w), w)
  })
}
add_scales("Erreygers index with the wealth scores within urban and rural areas",
  function(d, scale) {
    with(bootstrap_ci(erreygers(d, score = "wealth_area")), fmt_ci(est, low, high, 3))
  })
add_scales("Women with the same wealth score as another woman", function(d, scale) {
  sum(duplicated(d$variables$wealth_score))
})
add_scales("Curve above the diagonal: poorest % of women; highest point; GDM of the poorest 40%",
  function(d, scale) {
    v     <- arrange(d$variables, wealth_score)
    curve <- 100 * approx(c(0, cumsum(v$weight) / sum(v$weight)),
                          c(0, cumsum(v$weight * v$gdm) / sum(v$weight * v$gdm)), 0:100 / 100)$y
    above <- curve - 0:100
    paste(paste(which(above > 1e-6) - 1, collapse = " "), num(max(above), 1), num(curve[41]),
          sep = "; ")
  })
v    <- no_diabetes$variables
rank <- wealth_rank(v$wealth_score, v$weight)
add("Index of glucose: as measured, x 1.11",
    both = listed(c(concentration_index(v$fpg, rank, v$weight),
                    concentration_index(1.11 * v$fpg, rank, v$weight)), 4))
add_scales("Line of GDM against the wealth rank: slope, 1.5 x index; poorest, richest end, %",
  function(d, scale) {
    v <- mutate(d$variables, rank = wealth_rank(wealth_score, weight))
    b <- coef(lm(gdm ~ rank, v, weights = weight))
    paste0(listed(c(b[2], 1.5 * erreygers_index(v$gdm, v$rank, v$weight))), "; ",
           listed(100 * c(b[1], sum(b)), 0))
  })

# ---- 8. Decomposition -----------------------------------------------------------------------

start_method("Decomposition")
vars <- config$analysis$decomposition
add_scales("Predictions of the linear model; women above 1, below 0", function(d, scale) {
  p <- fitted(lm(reformulate(vars, "gdm"), d$variables, weights = weight))
  paste(from_to(p, 3), sum(p > 1), sum(p < 0), sep = "; ")
})
# The part of urban residence, with its mean effect from another model
add_scales("Part of urban residence: linear, logistic, Poisson model", function(d, scale) {
  v <- mutate(d$variables, is_urban = as.numeric(residence == "Urban"),
              rank = wealth_rank(wealth_score, weight))
  listed(sapply(list(gaussian(), binomial(), poisson()), function(family) {
    m <- suppressWarnings(glm(reformulate(vars, "gdm"), family, v, weights = weight))
    effect <- coef(m)[[urban]] * weighted.mean(family$mu.eta(m$linear.predictors), v$weight)
    4 * effect * weighted.mean(v$is_urban, v$weight) *
      concentration_index(v$is_urban, v$rank, v$weight)
  }), 3)
})
add_scales("Share of urban residence in the index, % (95% CI)", function(d, scale) {
  share <- apply(boot[d$variables$row, ], 2, function(w) {
    parts <- decompose(d$variables, w)
    100 * parts[[urban]] / parts[["total"]]
  })
  with(bootstrap_ci(share), fmt_ci(est, low, high, 1))
})
# All groups of a variable together. This part should not depend on the reference category
parts_together <- function(data) {
  parts <- decompose(data, data$weight)
  sapply(c("education", "trimester", urban, "unexplained"), function(v) {
    sum(parts[startsWith(names(parts), v)])
  })
}
add_scales("Education, trimester: all groups together", function(d, scale) {
  listed(parts_together(d$variables)[1:2], 3)
})
add_scales("Largest change of a part with higher education as the reference", function(d, scale) {
  other <- mutate(d$variables, education = relevel(education, "Higher"))
  num(max(abs(parts_together(other) - parts_together(d$variables))), 3)
})
add_scales("Share of wealth if it is one of the factors, %", function(d, scale) {
  parts <- decompose(d$variables, d$variables$weight, c(vars, "wealth"))
  num(100 * sum(parts[startsWith(names(parts), "wealth")]) / parts[["total"]])
})

# ---- 9. Bootstrap ---------------------------------------------------------------------------

start_method("Bootstrap")
index <- lapply(designs, erreygers)
add_scales("Erreygers index: bias in % of the SE; skewness", function(d, scale) {
  b <- index[[scale]][-1]
  paste(num(100 * (mean(b) - index[[scale]][1]) / sd(b)), num(skewness(b), 2), sep = "; ")
})
# BCa interval (Efron 1987): the percentiles are corrected for bias and for skewness
jackknife_weights <- weights(jackknife, "analysis")[seq_len(nrow(sample)), ]
add_scales("Erreygers index with the BCa interval", function(d, scale) {
  b     <- index[[scale]][-1]
  jack  <- erreygers(d, jackknife_weights)
  bias  <- qnorm(mean(b < index[[scale]][1]))
  speed <- sum((mean(jack) - jack)^3) / (6 * sum((mean(jack) - jack)^2)^1.5)
  z     <- bias + qnorm(c(0.025, 0.975))
  ci    <- quantile(b, pnorm(bias + z / (1 - speed * z)))
  fmt_ci(index[[scale]][1], ci[[1]], ci[[2]], 3)
})

# Bootstrap weights as in 01_data.R, written out: in each stratum with n clusters, n - 1 clusters
# are drawn with replacement, and the weight of a cluster is multiplied by the number of times
# that it is drawn x n / (n - 1)
draw_bootstrap <- function(women, seed) {
  set.seed(seed)
  clusters <- distinct(women, stratum, cluster)
  times    <- matrix(0, nrow(clusters), n_boot)
  for (s in unique(clusters$stratum)) {
    rows  <- which(clusters$stratum == s)
    n     <- length(rows)
    mixed <- sample(n)
    times[rows, ] <- replicate(n_boot, tabulate(sample(mixed, n - 1, replace = TRUE), n)) *
      n / (n - 1)
  }
  women <- filter(women, in_sample)
  cbind(women$weight, times[match(women$cluster, clusters$cluster), ] * women$weight)
}
draws <- lapply(c(seed, 1:9), draw_bootstrap, women = women)
stopifnot(all.equal(draws[[1]], boot, check.attributes = FALSE))
add_scales("Erreygers index, ten seeds: lower limit; upper limit", function(d, scale) {
  ci <- bind_rows(lapply(draws, function(w) bootstrap_ci(erreygers(d, w))))
  paste(from_to(ci$low, 3), from_to(ci$high, 3), sep = "; ")
})
add("Correlation between the scales: PR for urban residence, PR for highest wealth",
    both = listed(sapply(c(urban, highest), function(t) {
      cor(boot_coefs$unconverted[t, ], boot_coefs$released[t, ])
    })))
women_2017 <- readRDS(women_2017_file) |> mutate(row = row_number())
add("Erreygers index in the BDHS 2017-18", both = with(
  bootstrap_ci(erreygers(changed(women_2017, "released"), draw_bootstrap(women_2017, seed))),
  fmt_ci(est, low, high, 3)))

# ---- 10. Glucose scale ----------------------------------------------------------------------

start_method("Glucose scale")
no_code <- function(x) replace(x, x %in% 994:996, NA)
men     <- filter(members, !is.na(no_code(sb367)), !is.na(no_code(sb367g)))
add("Released value = reading x 1.11 / 18, men",
    both = paste(sum(abs(men$sb367 * 1.11 / 18 - men$sb367g) <= 0.0501), "of", nrow(men)))
add("Highest reading, mg/dL", both = max(no_code(c(members$sb267, members$sb367)), na.rm = TRUE))

# The analyser shows whole numbers of mg/dL. If they are multiplied by a factor and rounded to one
# decimal, some values come from two readings and others from only one. Was a factor used? The
# number of people with each value is fitted with a smooth curve, without this pattern and with
# it. The model with the smallest deviance is the best (47 degrees of freedom)
rounding_pattern <- function(fpg) {
  values   <- 35:90                                  # 3.5 to 9.0 mmol/L
  count    <- as.numeric(table(factor(round(10 * fpg), values)))
  readings <- function(f) as.numeric(table(factor(round((1:400) * f / 18 * 10), values)))
  listed(sapply(list(rep(1, 56), readings(1), readings(1.11)), function(readings) {
    deviance(glm(count ~ splines::ns(values, 8), poisson(), offset = log(pmax(readings, 0.5))))
  }), 1)
}
tested  <- filter(members, !is.na(no_code(sb267)), !is.na(no_code(sb267g)))
glucose <- haven::read_dta(file.path(folders$raw_2017, "BDPR7RFL.DTA"), col_select = "sb335b")
add("Rounding pattern, deviance: no factor, factor 1.00, factor 1.11",
    rounding_pattern(tested$sb267 / 18), rounding_pattern(tested$sb267g))
add("The same in the BDHS 2017-18", both = rounding_pattern(no_code(glucose$sb335b) / 10))

# Women without known diabetes, by the reading of the analyser. The limits are 5.1 and 7.0 mmol/L on
# the released scale (82 and 113 mg/dL) and on the unconverted scale (92 and 126 mg/dL)
reading <- round(18 * v$fpg_unconverted)
add("Women with a reading below 82, 82-91, 92-112, 113-125, and 126 mg/dL or above",
    both = paste(table(cut(reading, c(0, 82, 92, 113, 126, Inf), right = FALSE)), collapse = ", "))
add("Women within 5 mg/dL of the limit for GDM, %", num(100 * mean(abs(reading - 92) <= 5)))
add("Women with 90 or 91 mg/dL; rural women among them",
    paste(sum(reading %in% 90:91), sum(reading %in% 90:91 & v$residence == "Rural"), sep = "; "))
for (change in c(-5, -1, 1, 2, 5)) {
  d <- update(no_diabetes, fpg = (reading + change) / 18,
              gdm = ifelse(fpg >= diabetes_from, NA, as.numeric(fpg >= gdm_from)))
  d <- subset(d, !is.na(gdm))
  add(sprintf("All readings %+d mg/dL: GDM, %%; PR for urban residence", change),
      paste(num(gdm_percent(d)$percent, 1), ratio_of(fit_poisson(d), urban), sep = "; "))
}

# ---- 11. Other measurements, number of tests and sample size --------------------------------

start_method("Other measurements, number of tests and sample size")
add("Hours since eating: median, smallest",
    both = listed(c(median(sample$hours_since_meal), min(sample$hours_since_meal)), 1))
add_scales("PR for urban residence with hours since eating in the model", function(d, scale) {
  ratio_of(fit_poisson(d, c(covariates, "hours_since_meal")), urban)
})
add_scales("Women with hypertension", function(d, scale) sum(d$variables$hypertension == "Yes"))

# Holm's correction for the four main tests: two PRs on two scales
p    <- sapply(poisson_models, function(m) with(ratios(m), setNames(p, term))[c(urban, highest)])
holm <- replace(p, 1:4, p.adjust(p, "holm"))
for (t in c(urban, highest)) {
  label <- if (t == urban) "urban residence" else "highest wealth"
  add(paste0("PR for ", label, ": p; p with Holm's correction"),
      listed(c(p[t, "unconverted"], holm[t, "unconverted"]), 4),
      listed(c(p[t, "released"], holm[t, "released"]), 4))
}
add_scales("Smallest PR found with 80% power: urban residence, highest wealth", function(d, scale) {
  se <- SE(poisson_models[[scale]])[c(urban, highest)]
  listed(exp((qt(0.975, degf(d)) + qnorm(0.8)) * se))
})

write.csv(checks, file.path(folders$tables, "assumption_checks.csv"), row.names = FALSE)
message("saved: ", config$folders$tables, "/assumption_checks.csv")
