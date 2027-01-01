# run_all.R
# Runs the whole analysis, from the raw files to all tables and figures (about 1 minute):
#   source("analysis/run_all.R")          in the R console, or
#   Rscript analysis/run_all.R            in a terminal
# After 01_data.R has run once, every other script can also be run alone.

scripts <- c("01_data.R",                 # data, Fig. 1, Table 1
             "02_models.R",               # Tables 2, 3 and S2
             "03_inequality.R",           # Tables 4 and S3, Fig. 2
             "04_sensitivity.R",          # Tables S4 and S5
             "05_bdhs2017_18.R",          # Table S1
             "06_assumption_checks.R")    # checks of the methods

for (script in scripts) {
  message("\n==== ", script, " ====")
  seconds <- system.time(source(here::here("analysis", script), local = new.env()))[["elapsed"]]
  message(script, " finished in ", round(seconds), " seconds")
}
