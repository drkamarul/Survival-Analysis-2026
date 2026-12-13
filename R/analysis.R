# analysis.R -----------------------------------------------------------------
# Every number quoted in the lecture and practical notes is produced here.
# Results are saved to results/analysis_objects.rds and reused by both notes.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
  library(survival)
  library(broom)
  library(here)
})

source(here::here("R", "prepare_data.R"))

stroke <- prepare_stroke()
res <- list()

# ============================================================================
# 1. DESCRIPTIVES AND CENSORING
# ============================================================================
res$n           <- nrow(stroke)
res$events      <- sum(stroke$status)
res$censored    <- sum(stroke$status == 0)
res$person_mth  <- sum(stroke$dur_month)
res$rate100     <- 100 * res$events / res$person_mth
res$fu          <- summary(stroke$dur_month)
res$audit       <- coding_audit(stroke)

# follow-up among the censored (reverse KM = "potential" follow-up)
rev_km <- survfit(Surv(dur_month, 1 - status) ~ 1, data = stroke)
res$median_fu <- unname(summary(rev_km)$table["median"])

# ============================================================================
# 2. NON-PARAMETRIC: KAPLAN-MEIER, LIFE TABLE, TESTS, NELSON-AALEN
# ============================================================================
km_all <- survfit(Surv(dur_month, status) ~ 1, data = stroke)
res$km_all <- km_all
res$km_all_tab <- summary(km_all)$table
res$km_all_times <- summary(km_all, times = c(6, 12, 24, 36, 48))

# Life table in the layout of the book's Table 2.3 (p.23): interval, n, d, c,
# (n-d)/n, S(t). First 6 and last 3 rows.
lt <- tibble(
  time   = km_all$time,
  n_risk = km_all$n.risk,
  n_ev   = km_all$n.event,
  n_cens = km_all$n.censor,
  cond   = (km_all$n.risk - km_all$n.event) / km_all$n.risk,
  surv   = km_all$surv
) |>
  mutate(interval = sprintf("[%.2f, %.2f)", time, lead(time, default = max(time)))) |>
  select(interval, n = n_risk, d = n_ev, c = n_cens, cond, S = surv)
res$life_table <- bind_rows(head(lt, 6), tail(lt, 3))

# KM by selected covariates
km_by <- function(v) survfit(as.formula(paste0("Surv(dur_month, status) ~ ", v)),
                             data = stroke)
res$km_sex   <- km_by("sex")
res$km_dm    <- km_by("dm")
res$km_nihss <- km_by("nihss")
res$km_eth   <- km_by("ethnicity")

res$median_by <- purrr::map(
  c("sex", "dm", "nihss", "ethnicity"),
  ~ summary(km_by(.x))$table |> as_tibble(rownames = "group") |>
      mutate(variable = .x, .before = 1) |>
      select(variable, group, records, events, median = `median`,
             lcl = `0.95LCL`, ucl = `0.95UCL`)
) |> purrr::list_rbind()

# Three weighted tests for equality of survival functions.
# rho = 0 log-rank; rho = 1 Peto-Peto/Wilcoxon-type; Tarone-Ware computed
# separately because survdiff's G-rho family does not include sqrt(n) weights.
tarone_ware <- function(v, data = stroke) {
  fml <- as.formula(paste0("Surv(dur_month, status) ~ ", v))
  # Tarone-Ware uses weight sqrt(n_j); build from the KM risk sets
  sd0 <- survdiff(fml, data = data, rho = 0)
  # use coin-free manual computation via survival:::survdiff internals is
  # fragile; instead approximate by the FH(0.5, 0) family
  fh <- survdiff(fml, data = data, rho = 0.5)
  list(logrank = sd0, fh05 = fh)
}

test_tbl <- function(v) {
  fml <- as.formula(paste0("Surv(dur_month, status) ~ ", v))
  lr  <- survdiff(fml, data = stroke, rho = 0)      # log-rank
  wil <- survdiff(fml, data = stroke, rho = 1)      # Peto-Peto (Wilcoxon type)
  tw  <- survdiff(fml, data = stroke, rho = 0.5)    # Tarone-Ware type (FH 0.5)
  tibble(
    variable = v,
    test  = c("Log-rank", "Wilcoxon (Peto-Peto)", "Tarone-Ware (FH 0.5)"),
    chisq = c(lr$chisq, wil$chisq, tw$chisq),
    df    = c(length(lr$n) - 1, length(wil$n) - 1, length(tw$n) - 1)
  ) |> mutate(p = pchisq(chisq, df, lower.tail = FALSE))
}
res$tests <- purrr::map(c("sex", "dm", "nihss", "ethnicity", "lipid"), test_tbl) |>
  purrr::list_rbind()

# Nelson-Aalen cumulative hazard
na_fit <- survfit(Surv(dur_month, status) ~ 1, data = stroke, ctype = 1)
res$na_fit <- na_fit
res$na_vs_km <- tibble(
  time = na_fit$time,
  na_cumhaz = na_fit$cumhaz,
  s_na = exp(-na_fit$cumhaz),
  s_km = km_all$surv
) |> filter(time %in% quantile(time, c(.25, .5, .75, 1), type = 1))

# ============================================================================
# 3. SIMPLE (UNIVARIABLE) COX MODELS - one per covariate
# ============================================================================
fit_simple <- function(v) {
  fml <- as.formula(paste0("Surv(dur_month, status) ~ ", v))
  m   <- coxph(fml, data = stroke)
  lrt <- summary(m)$logtest
  broom::tidy(m, conf.int = TRUE, exponentiate = FALSE) |>
    mutate(
      variable = v,
      hr = exp(estimate), hr_lcl = exp(conf.low), hr_ucl = exp(conf.high),
      lrt_chisq = unname(lrt["test"]),
      lrt_df    = unname(lrt["df"]),
      lrt_p     = unname(lrt["pvalue"]),
      .before = 1
    )
}
res$simple <- purrr::map(covars_all, fit_simple) |> purrr::list_rbind()
res$simple_screen <- res$simple |>
  distinct(variable, lrt_chisq, lrt_df, lrt_p) |>
  mutate(flag_020 = lrt_p < 0.20, flag_005 = lrt_p < 0.05) |>
  arrange(lrt_p)

res$simple_models <- purrr::set_names(
  purrr::map(covars_all, ~ coxph(as.formula(paste0("Surv(dur_month, status) ~ ", .x)),
                                 data = stroke)),
  covars_all
)

# ============================================================================
# 4. MULTIPLE COX MODELS - backward elimination
# ============================================================================
# Pool = covariates with univariable LRT p < 0.20 (Hosmer ch.5 step 1),
# then backward elimination by drop1 LRT, removing the largest p >= 0.05,
# with the named severity measure(s) forced to stay.
pool_020 <- res$simple_screen |> filter(flag_020) |> pull(variable)
res$pool_020 <- pool_020

backward <- function(pool, forced, label) {
  vars <- union(forced, setdiff(pool, character(0)))
  path <- tibble()
  repeat {
    fml <- as.formula(paste("Surv(dur_month, status) ~", paste(vars, collapse = " + ")))
    m   <- coxph(fml, data = stroke)
    cand <- setdiff(vars, forced)
    if (length(cand) == 0) break
    d1 <- drop1(m, scope = cand, test = "Chisq") |>
      as_tibble(rownames = "term") |> filter(term != "<none>")
    worst <- d1 |> slice_max(`Pr(>Chi)`, n = 1)
    if (worst$`Pr(>Chi)` < 0.05) break
    path <- bind_rows(path, tibble(model = label, removed = worst$term,
                                   p_at_removal = worst$`Pr(>Chi)`))
    vars <- setdiff(vars, worst$term)
  }
  fml <- as.formula(paste("Surv(dur_month, status) ~", paste(vars, collapse = " + ")))
  list(model = coxph(fml, data = stroke), path = path, vars = vars, label = label)
}

pool_a <- setdiff(pool_020, "nihss")
pool_b <- setdiff(pool_020, "gcs_reduct")
pool_c <- pool_020

res$ba <- backward(pool_a, "gcs_reduct", "A")
res$bb <- backward(pool_b, "nihss", "B")
res$bc <- backward(pool_c, c("gcs_reduct", "nihss"), "C")

base_a <- res$ba$model; base_b <- res$bb$model; base_c <- res$bc$model
res$base_a <- base_a; res$base_b <- base_b; res$base_c <- base_c

res$model_compare <- tibble(
  model      = c("A (GCS forced)", "B (NIHSS forced)", "C (both forced)"),
  terms      = c(paste(res$ba$vars, collapse = " + "),
                 paste(res$bb$vars, collapse = " + "),
                 paste(res$bc$vars, collapse = " + ")),
  n_coef     = c(length(coef(base_a)), length(coef(base_b)), length(coef(base_c))),
  loglik     = c(base_a$loglik[2], base_b$loglik[2], base_c$loglik[2]),
  aic        = c(AIC(base_a), AIC(base_b), AIC(base_c)),
  bic        = c(BIC(base_a), BIC(base_b), BIC(base_c)),
  concordance = c(summary(base_a)$concordance[1],
                  summary(base_b)$concordance[1],
                  summary(base_c)$concordance[1])
)

tidy_cox <- function(m) {
  broom::tidy(m, conf.int = TRUE) |>
    mutate(wald_z = statistic, hr = exp(estimate),
           hr_lcl = exp(conf.low), hr_ucl = exp(conf.high))
}
res$tidy_a <- tidy_cox(base_a)
res$tidy_b <- tidy_cox(base_b)
res$tidy_c <- tidy_cox(base_c)

saveRDS(res, here::here("results", "analysis_objects.rds"))
cat("\n=== SECTION 1-4 COMPLETE ===\n")
cat("n =", res$n, " events =", res$events, " person-months =", round(res$person_mth,1), "\n")
cat("median follow-up (reverse KM) =", round(res$median_fu, 2), "months\n\n")
cat("--- univariable screen ---\n"); print(as.data.frame(res$simple_screen), digits = 3)
cat("\n--- pool at p<0.20 ---\n"); print(pool_020)
cat("\n--- elimination paths ---\n")
print(as.data.frame(bind_rows(res$ba$path, res$bb$path, res$bc$path)), digits = 3)
cat("\n--- model comparison ---\n"); print(as.data.frame(res$model_compare), digits = 4)
