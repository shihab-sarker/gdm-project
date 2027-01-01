# 03_inequality.R
# Wealth-related inequality in GDM on both glucose scales: concentration indices (Table 4),
# decomposition of the Erreygers index (Table S3), and Fig. 2. Needs the files made by 01_data.R.
#
# Everything is calculated 1,001 times: first with the sampling weights, then with the weights
# of each of the 1,000 bootstrap samples, which give the 95% CIs.

source(here::here("analysis", "00_setup.R"))
women   <- readRDS(women_2022_file) |> filter(in_sample) |> mutate(row = row_number())
w       <- cbind(women$weight, readRDS(bootstrap_file))    # one column for each calculation
numbers <- c()

# The women analysed on each scale. gdm is 1 for a woman with GDM and 0 for a woman without
data <- on_both_scales(function(scale) {
  women |> mutate(gdm = women[[paste0("gdm_", scale)]]) |> filter(!is.na(gdm))
})

# ---- 1. Concentration indices of GDM and of fasting glucose (Table 4) -----------------------

index_gdm <- lapply(data, function(d) {
  apply(w[d$row, ], 2, function(w) {
    rank <- wealth_rank(d$wealth_score, w)
    C    <- concentration_index(d$gdm, rank, w)
    c(Erreygers = erreygers_index(d$gdm, rank, w),
      Wagstaff  = C / (1 - weighted.mean(d$gdm, w)),
      Relative  = C)
  })
})
# Fasting glucose: all women without known diabetes, relative index only
d <- filter(women, !known_diabetes)
index_fpg <- on_both_scales(function(scale) {
  apply(w[d$row, ], 2, function(w) {
    concentration_index(d[[paste0("fpg_", scale)]], wealth_rank(d$wealth_score, w), w)
  })
})

table4 <- data.frame(
  Outcome = c(first_row("Gestational diabetes", 3), "Fasting plasma glucose"),
  Index   = paste(c("Erreygers", "Wagstaff", "Relative", "Relative"), "index"))
for (scale in names(scales)) {
  r <- bind_rows(apply(rbind(index_gdm[[scale]], index_fpg[[scale]]), 1, bootstrap_ci))
  table4[[paste0(scales[[scale]], ": Estimate")]] <- num(r$est, 3)
  table4[[paste0(scales[[scale]], ": 95% CI")]]   <- fmt_limits(r$low, r$high, 3)
}
save_table(table4, "table4",
           "Table 4. Concentration indices of gestational diabetes and fasting glucose, BDHS 2022")

r <- bootstrap_ci(index_gdm$unconverted["Erreygers", ] - index_gdm$released["Erreygers", ])
numbers["Erreygers index, unconverted - released scale"] <- fmt_ci(r$est, r$low, r$high, 3)

# ---- 2. Decomposition of the Erreygers index (Table S3) -------------------------------------

parts    <- lapply(data, function(d) apply(w[d$row, ], 2, function(w) decompose(d, w)))
parts_ci <- lapply(parts, function(x) bind_rows(apply(x, 1, bootstrap_ci), .id = "term"))

# Names of the factors, for example "Place of residence: Urban"
rows   <- table_rows(women, config$analysis$decomposition) |>
  filter(term %in% rownames(parts$released))                         # without reference categories
labels <- paste0(var_labels[rows$variable],
                 ifelse(rows$Category == "Per unit", "", paste0(": ", rows$Category)))
tableS3 <- data.frame(Factor = c("Erreygers index (total)", labels, "Unexplained (residual)"))
for (scale in names(scales)) {
  r <- parts_ci[[scale]]
  tableS3[[paste0(scales[[scale]], ": Contribution")]] <- num(r$est, 3)
  tableS3[[paste0(scales[[scale]], ": 95% CI")]]       <- fmt_limits(r$low, r$high, 3)
}
save_table(tableS3, "tableS3",
           "Table S3. Contribution of each factor to the Erreygers index of GDM, BDHS 2022")

share <- 100 * parts$released[, 1] / parts$released["total", 1]
numbers["Share of urban residence in the released index, %"] <- num(share["residenceUrban"], 1)
numbers["Unexplained share of the released index, %"]        <- num(share["unexplained"], 1)
save_numbers(numbers, "numbers_03_inequality", "Numbers in the text: wealth-related inequality")

# ---- 3. Concentration curves and decomposition (Fig. 2) -------------------------------------

# Cumulative share of GDM (y) among the poorest 0%, 1%, 2%, ..., 100% of the women (x). The curve
# is drawn at these points only: its exact corners would show the weight and the GDM of each woman
grid  <- seq(0, 1, by = 0.01)
curve <- lapply(data, function(d) {
  d <- summarise(group_by(d, wealth_score), all = sum(weight), cases = sum(weight * gdm))
  approx(c(0, cumsum(d$all) / sum(d$all)), c(0, cumsum(d$cases) / sum(d$cases)), grid, rule = 2)$y
})

colours    <- c(unconverted = "red", released = "blue")
line_types <- c(unconverted = 1, released = 2)                       # solid, dashed
symbols    <- c(unconverted = 16, released = 17)                     # circle, triangle
factor_names <- c(residenceUrban = "Urban residence", trimesterSecond = "Second trimester",
                  trimesterThird = "Third trimester", educationSecondary = "Secondary education",
                  educationHigher = "Higher education", "age_group25 or older" = "Age 25 or older",
                  bmi = "Pre-pregnancy BMI", unexplained = "Unexplained")

draw_inequality <- function() {
  layout(matrix(1:2, 1), widths = c(1, 1.35))
  par(mar = c(4.5, 4.5, 2.5, 1))
  plot(c(0, 1), c(0, 1), type = "n", main = "(a) Concentration curves of GDM",
       xlab = "Cumulative share of women", ylab = "Cumulative share of GDM")
  abline(0, 1, lty = 3)
  for (scale in names(scales)) {
    lines(grid, curve[[scale]], col = colours[[scale]], lty = line_types[[scale]])
  }
  legend("topleft", c("Unconverted", "Released", "Line of equality"), cex = 0.9,
         col = c(colours, "black"), lty = c(line_types, 3))

  # Factors in the order of their contribution on the unconverted scale, unexplained at the bottom
  r       <- filter(parts_ci$unconverted, !term %in% c("total", "unexplained"))
  factors <- c("unexplained", r$term[order(r$est)])
  r       <- filter(bind_rows(parts_ci, .id = "scale"), term != "total")
  par(mar = c(4.5, 10.5, 2.5, 1))
  plot(range(r$low, r$high, 0), c(0.7, length(factors) + 0.3), type = "n", yaxt = "n",
       main = "(b) Decomposition analysis", xlab = "Contribution to Erreygers index", ylab = "")
  title(ylab = "Factor", line = 9)
  axis(2, at = seq_along(factors), labels = factor_names[factors], las = 1)
  abline(v = 0, lty = 3)
  r$y <- match(r$term, factors) + ifelse(r$scale == "unconverted", 0.15, -0.15)
  arrows(r$low, r$y, r$high, r$y, angle = 90, code = 3, length = 0.03, col = colours[r$scale])
  points(r$est, r$y, pch = symbols[r$scale], col = colours[r$scale], cex = 0.8)
  legend("right", c("Unconverted", "Released"), cex = 0.9, pt.cex = 0.8,
         col = colours, pch = symbols)
}
save_figure(draw_inequality, "figure2", height = 3.8)
