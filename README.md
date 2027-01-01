# Gestational diabetes in the BDHS 2022: R code

R code of the paper "Glucose calibration, test timing and the socioeconomic gradient in
survey-measured gestational diabetes in Bangladesh using the BDHS 2022". It makes every table,
figure and number of the paper from the survey files.

## Data

The data are not ours to share. They are free for registered users of the DHS Program, on request
at <https://dhsprogram.com>. Save these Stata files in two folders. The code only reads them.

| Folder | Survey | Files |
|---|---|---|
| `data/raw/bdhs2022/` | BDHS 2022 | `BDIR81FL.DTA` (women), `BDPR81FL.DTA` (household members) |
| `data/raw/bdhs2017_18/` | BDHS 2017-18 | `BDIR7RFL.DTA` (women), `BDPR7RFL.DTA` (household members) |

## How to run

Use R 4.6.1 and open `gdm-project.Rproj` in RStudio, or start R in the project folder.

```r
install.packages("renv")        # once
renv::activate()                # once: the project gets its own packages. Then restart R
renv::restore()                 # once: installs the package versions of renv.lock
source("analysis/run_all.R")    # all scripts, about 1 minute
```

The scripts can also be run one by one, for example `source("analysis/02_models.R")`. Script 01 has to
be run first; the others do not need each other. Each script saves its results, so nothing has to be
repeated to go on with the next one. All paths use `here()`, so nothing has to be changed on another
computer.

| Script in `analysis/` | What it does | Results | Time |
|---|---|---|---|
| `00_setup.R` | reads the settings; names of the variables, shared functions (used by every script) | | |
| `01_data.R` | reads the files, makes the variables, selects and describes the study sample | `figure1`, `table1`, `sample_selection`, `numbers_01_data` | 20 s |
| `02_models.R` | prevalence of GDM and prevalence ratios (Poisson models) | `table2`, `table3`, `tableS2`, `numbers_02_models` | 5 s |
| `03_inequality.R` | concentration indices and curves, decomposition | `table4`, `tableS3`, `figure2`, `numbers_03_inequality` | 5 s |
| `04_sensitivity.R` | sensitivity analyses, other glucose thresholds, checks of the model | `tableS4`, `tableS5`, `thresholds`, `numbers_04_sensitivity` | 2 s |
| `05_bdhs2017_18.R` | comparison with the BDHS 2017-18 | `tableS1` | 1 s |
| `06_assumption_checks.R` | checks of the assumptions of every method; no table of the paper needs them | `assumption_checks` | 25 s |

Every table is printed in the terminal and saved as csv in `output/tables/`, with the same name as in
the paper. In a wide terminal window each table is in one piece. The files `numbers_*` and `thresholds`
have the numbers that are only in the text. The two figures are in `output/figures/`, as pdf and as png
(600 dpi).

`01_data.R` saves the clean data in `data/processed/`. These files have one row for each woman, so
they must not be shared. The files in `output/` have only summaries.

## Settings

All settings are in `config/config.yml`: the folders, the glucose limits for GDM and diabetes, the
factor between the two glucose scales, the variables of the models, the number of bootstrap samples, the
seed, and the size, resolution and font of the figures. For the results of the paper, `bootstrap` has to
be 1,000 and `seed` 123.

## Main definitions

- **Study sample:** pregnant women aged 18 years or older who were selected for the glucose test, had a
  valid value and had not eaten for at least 8 hours (276 women).
- **Two glucose scales:** `sb267` is the reading of the analyser in mg/dL. The released value `sb267g`, in
  mmol/L, is this reading x 1.11 / 18. The unconverted scale is the reading / 18. Every analysis is
  done on both scales.
- **GDM:** fasting glucose of 5.1 to 6.9 mmol/L. Women with known diabetes or with 7.0 mmol/L or above are
  left out, which leaves 267 women on the unconverted and 264 on the released scale.
- **Survey design:** sampling weight `v005`, cluster `v021`, stratum `v022`. The design is built with all
  women of the survey, and the study sample is a subset of it.
- **Wealth:** the models use three groups of similar size (tertiles of the study sample); the concentration
  indices use the wealth score itself.
- **Confidence intervals of the indices and of the decomposition:** Rao-Wu bootstrap, percentile intervals.
- All codes and categories are in `01_data.R`, next to the names of the variables in the survey files.

## Citation

The code is archived on Zenodo: <https://doi.org/10.5281/zenodo.23985656>. Please cite the paper (details
after publication) and the data: National Institute of Population Research and Training (NIPORT) and ICF
(2024). *Bangladesh Demographic and Health Survey 2022*. The DHS Program, ICF.
