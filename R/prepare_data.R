# prepare_data.R -------------------------------------------------------------
# Single source of truth for reading and recoding the stroke cohort.
# Sourced by BOTH the lecture note and the practical note so the two can
# never drift apart. Coding decisions are documented in CLAUDE.md.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
  library(janitor)
  library(here)
  library(readxl)
})

prepare_stroke <- function(path = here::here("data", "stroke_data_cooked_kim.xlsx")) {
  readxl::read_excel(path) |>
    janitor::clean_names() |>
    dplyr::select(-dplyr::any_of("who")) |>   # undocumented column, not modelled
    dplyr::mutate(
      # --- event and time ----------------------------------------------------
      status     = as.integer(status),          # 1 = died, 0 = censored
      dur_month  = as.numeric(dur_month),

      # --- demographic covariates -------------------------------------------
      sex = factor(sex, levels = c(0, 1), labels = c("Female", "Male")),

      # Ethnicity collapsed to TWO levels. Original code 1 -> "A";
      # original codes 2, 3 and 4 pooled -> "B". Code 4 had n = 5 with
      # 0 events and is not estimable on its own.
      ethnicity = factor(
        dplyr::if_else(ethnicity == 1, "A", "B"),
        levels = c("A", "B")
      ),

      # Marital status: letters, never numeric codes.
      married = factor(married, levels = c(1, 2, 3), labels = c("A", "B", "C")),

      # --- comorbidities: all No / Yes with No as reference ------------------
      dplyr::across(
        c(dm, hpt, ckd, af, hf_ihd, lipid, smoke),
        ~ factor(.x, levels = c(0, 1), labels = c("No", "Yes"))
      ),

      # --- severity measures -------------------------------------------------
      # NIHSS is an ordinal severity band; numeric labels 1-5 are retained
      # because they are a recognised clinical banding. Reference = 1.
      nihss = factor(nihss, levels = 1:5),

      # GCS reduction, continuous. In this revised dataset the data owner has
      # recoded 53 impossible values of 15 (which implied GCS = 0) to 0.
      gcs_reduct = as.numeric(gcs_reduct),

      # centred age, used for covariate-adjusted survival curves
      age_c = age - mean(age)
    )
}

# Covariate sets used throughout ---------------------------------------------
covars_all <- c(
  "age", "sex", "ethnicity", "married", "dm", "hpt", "ckd", "af",
  "hf_ihd", "lipid", "smoke", "gcs_reduct", "nihss"
)

covars_labels <- c(
  age        = "Age (years)",
  sex        = "Sex",
  ethnicity  = "Ethnicity",
  married    = "Marital status",
  dm         = "Diabetes mellitus",
  hpt        = "Hypertension",
  ckd        = "Chronic kidney disease",
  af         = "Atrial fibrillation",
  hf_ihd     = "Heart failure / IHD",
  lipid      = "Abnormal lipid profile",
  smoke      = "Smoking",
  gcs_reduct = "GCS reduction",
  nihss      = "NIHSS band"
)

# Coding audit ----------------------------------------------------------------
# Printed once during the analysis run so the recoding is documented in
# output, not only in prose.
coding_audit <- function(dat) {
  cat_vars <- dat |>
    dplyr::select(dplyr::any_of(covars_all)) |>
    dplyr::select(dplyr::where(is.factor)) |>
    names()

  purrr::map(cat_vars, function(v) {
    dat |>
      dplyr::count(.data[[v]], status) |>
      tidyr::pivot_wider(names_from = status, values_from = n,
                         values_fill = 0, names_prefix = "status_") |>
      dplyr::rename(level = 1) |>
      dplyr::mutate(variable = v, .before = 1) |>
      dplyr::mutate(level = as.character(level))
  }) |>
    purrr::list_rbind() |>
    dplyr::rename(censored = status_0, events = status_1) |>
    dplyr::mutate(n = censored + events)
}
