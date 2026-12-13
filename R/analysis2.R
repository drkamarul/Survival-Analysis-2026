# analysis2.R ----------------------------------------------------------------
# Sections 5-9 on the revised dataset (stroke_data_cooked_kim.xlsx):
#   5. scale of the continuous covariates
#   6. interaction screening and the preferred model (continuous x binary)
#   7. covariate-adjusted survival and the RISK SCORE
#   8. influential observations: with vs without comparison
#   9. model adequacy
# Appends to results/analysis_objects.rds.
# ---------------------------------------------------------------------------

Sys.setlocale("LC_ALL", "C.UTF-8")
suppressPackageStartupMessages({
  library(tidyverse); library(survival); library(broom); library(here); library(mfp)
})
source(here::here("R", "prepare_data.R"))
stroke <- prepare_stroke()
res <- readRDS(here::here("results", "analysis_objects.rds"))
base_a <- res$base_a; base_b <- res$base_b; base_c <- res$base_c

# ============================================================================
# 5. SCALE OF THE CONTINUOUS COVARIATES  (Hosmer ch.5, p.136)
# ============================================================================
null_fit <- coxph(Surv(dur_month, status) ~ 1, data = stroke)
res$mart_null <- tibble(age = stroke$age, gcs_reduct = stroke$gcs_reduct,
                        mart = residuals(null_fit, type = "martingale"))

quartile_check <- function(v) {
  br <- unique(quantile(stroke[[v]], probs = c(0, .25, .5, .75, 1), type = 1))
  if (length(br) < 3) return(NULL)
  d <- stroke |> mutate(q = cut(.data[[v]], breaks = br, include.lowest = TRUE))
  m <- coxph(Surv(dur_month, status) ~ q, data = d)
  mid <- d |> group_by(q) |> summarise(mid = median(.data[[v]]), .groups = "drop")
  tibble(variable = v, level = levels(d$q), midpoint = mid$mid,
         coef = c(0, unname(coef(m))))
}
res$quartile_check <- purrr::map(c("age", "gcs_reduct"), quartile_check) |>
  purrr::list_rbind()

set.seed(2026)
fp_fit <- mfp(Surv(dur_month, status) ~ fp(age) + fp(gcs_reduct) + nihss +
                dm + lipid + hf_ihd + ethnicity, family = cox, data = stroke,
              select = 0.05, verbose = FALSE)
res$fp_formula <- paste(deparse(fp_fit$formula), collapse = " ")
res$fp_terms   <- names(coef(fp_fit))
res$fp_vs_c    <- tibble(model = c("Model C (linear age, linear GCS)", "mfp model"),
                         aic = c(AIC(base_c), AIC(fp_fit)))

# ============================================================================
# 6. INTERACTION SCREENING AND THE PREFERRED MODEL
# ============================================================================
cont_terms <- c("age", "gcs_reduct")
cat_terms  <- c("nihss", "dm", "lipid", "hf_ihd", "ethnicity")
ints <- as.vector(outer(cont_terms, cat_terms, paste, sep = ":"))

screen_int <- function(base, ix) {
  fit <- coxph(update(formula(base), paste("~ . +", ix)), data = stroke)
  a   <- anova(base, fit)
  tibble(interaction = ix, df = a$Df[2], lrt_chisq = a$Chisq[2],
         p_lrt = a$`Pr(>|Chi|)`[2], aic = AIC(fit),
         type = if_else(a$Df[2] == 1, "continuous x binary",
                        "continuous x multi-level"))
}
res$int_screen <- purrr::map(ints, ~ screen_int(base_c, .x)) |>
  purrr::list_rbind() |> arrange(p_lrt)

best_int   <- "gcs_reduct:hf_ihd"      # continuous x binary, best LRT and AIC
res$best_int  <- best_int
res$int_cont  <- "gcs_reduct"
res$int_cat   <- "hf_ihd"

pref <- coxph(update(formula(base_c), paste("~ . +", best_int)), data = stroke)
res$pref_model <- pref
res$pref_anova <- anova(base_c, pref)
res$tidy_pref  <- broom::tidy(pref, conf.int = TRUE) |>
  mutate(hr = exp(estimate), hr_lcl = exp(conf.low), hr_ucl = exp(conf.high))
res$pref_concordance <- summary(pref)$concordance
res$pref_tests <- list(logtest = summary(pref)$logtest,
                       waldtest = summary(pref)$waldtest,
                       sctest = summary(pref)$sctest)

# --- the interaction, worked out both ways ---------------------------------
b <- coef(pref); V <- vcov(pref)
ixname <- "gcs_reduct:hf_ihdYes"

# (a) effect of a 1-unit rise in GCS reduction, within each hf_ihd group
slope_tbl <- tibble(
  hf_ihd = c("No", "Yes"),
  log_hr = c(b[["gcs_reduct"]], b[["gcs_reduct"]] + b[[ixname]]),
  se = c(sqrt(V["gcs_reduct", "gcs_reduct"]),
         sqrt(V["gcs_reduct", "gcs_reduct"] + V[ixname, ixname] +
                2 * V["gcs_reduct", ixname]))
) |>
  mutate(hr = exp(log_hr), lcl = exp(log_hr - 1.96 * se),
         ucl = exp(log_hr + 1.96 * se))
res$slopes <- slope_tbl

# (b) HR for heart failure/IHD AT stated values of GCS reduction  (Table 6.7)
hr_hf_at <- function(values) {
  purrr::map(values, function(g) {
    est <- b[["hf_ihdYes"]] + g * b[[ixname]]
    se  <- sqrt(V["hf_ihdYes", "hf_ihdYes"] + g^2 * V[ixname, ixname] +
                  2 * g * V["hf_ihdYes", ixname])
    tibble(gcs = g, log_hr = est, se = se, hr = exp(est),
           lcl = exp(est - 1.96 * se), ucl = exp(est + 1.96 * se),
           z = est / se, p = 2 * pnorm(-abs(est / se)))
  }) |> purrr::list_rbind()
}
res$hr_hf_at      <- hr_hf_at(c(0, 1, 2, 3, 4, 5, 8, 10, 13))
res$hr_hf_curve   <- hr_hf_at(seq(0, 13, by = 0.25))

# (c) log hazard contributed by GCS reduction within each group, for plotting
res$loghaz_curve <- expand_grid(gcs = seq(0, 13, by = 0.25),
                                hf_ihd = c("No", "Yes")) |>
  mutate(log_hazard = if_else(
    hf_ihd == "No",
    b[["gcs_reduct"]] * gcs,
    b[["gcs_reduct"]] * gcs + b[["hf_ihdYes"]] + b[[ixname]] * gcs))

# where the two hazards cross (log HR for hf_ihd = 0)
res$hf_crossover <- -b[["hf_ihdYes"]] / b[[ixname]]

# ============================================================================
# 7. COVARIATE-ADJUSTED SURVIVAL AND THE RISK SCORE
# ============================================================================
res$basehaz_pref <- basehaz(pref, centered = FALSE) |> as_tibble()

lp <- predict(pref, type = "lp")                 # risk score, centred by coxph
res$risk_score <- tibble(id = stroke$id, lp = lp,
                         status = stroke$status, time = stroke$dur_month)
res$risk_summary <- summary(lp)
res$risk_quartile_cuts <- quantile(lp, c(0, .25, .5, .75, 1))

# a worked risk score for two example patients
X <- model.matrix(pref)
res$example_patients <- tibble(
  id = stroke$id, lp = lp, age = stroke$age, nihss = stroke$nihss,
  gcs_reduct = stroke$gcs_reduct, dm = stroke$dm, hf_ihd = stroke$hf_ihd
) |> filter(id %in% c(id[which.min(lp)], id[which.max(lp)]))

# adjusted survival by risk-score quartile: use the median patient of each quartile
q <- cut(lp, breaks = res$risk_quartile_cuts, include.lowest = TRUE, labels = 1:4)
rep_rows <- tibble(idx = seq_along(lp), lp = lp, q = q) |>
  group_by(q) |>
  slice_min(abs(lp - median(lp)), n = 1, with_ties = FALSE) |>
  ungroup()
res$risk_quartile_rows <- rep_rows
res$adj_surv_risk <- survfit(pref, newdata = stroke[rep_rows$idx, ])
res$risk_quartile_lp <- rep_rows$lp

# modified risk score (Hosmer p.203): remove the contribution of the covariates
# being displayed, then take the median of the remainder
disp <- c("gcs_reduct", "hf_ihdYes", ixname)
res$mod_risk_median <- median(lp - as.vector(X[, disp, drop = FALSE] %*% b[disp]))

nd_int <- expand_grid(gcs_reduct = c(0, 4, 8),
                      hf_ihd = factor(c("No", "Yes"), levels = c("No", "Yes"))) |>
  mutate(nihss = factor(3, levels = 1:5), age = mean(stroke$age),
         dm = factor("No", levels = levels(stroke$dm)),
         lipid = factor("No", levels = levels(stroke$lipid)),
         ethnicity = factor("A", levels = levels(stroke$ethnicity)))
res$nd_int <- nd_int
res$adj_surv_int <- survfit(pref, newdata = nd_int)

nd_nihss <- tibble(nihss = factor(1:5, levels = 1:5),
                   gcs_reduct = median(stroke$gcs_reduct),
                   age = mean(stroke$age),
                   dm = factor("No", levels = levels(stroke$dm)),
                   lipid = factor("No", levels = levels(stroke$lipid)),
                   hf_ihd = factor("No", levels = levels(stroke$hf_ihd)),
                   ethnicity = factor("A", levels = levels(stroke$ethnicity)))
res$nd_nihss <- nd_nihss
res$adj_surv_nihss <- survfit(pref, newdata = nd_nihss)

# ============================================================================
# 8. INFLUENTIAL OBSERVATIONS: WITH vs WITHOUT
# ============================================================================
infl <- tibble(id = stroke$id,
               ld = residuals(pref, type = "dfbetas") |>
                 apply(1, function(r) sum(r^2)))
cut_3sd <- mean(infl$ld) + 3 * sd(infl$ld)
res$infl_all      <- infl
res$infl_cutoff   <- cut_3sd
res$infl_flagged  <- infl |> filter(ld > cut_3sd) |> arrange(desc(ld)) |>
  left_join(stroke |> select(id, age, gcs_reduct, nihss, dm, hf_ihd,
                             dur_month, status), by = "id")
res$n_flagged <- nrow(res$infl_flagged)

stroke_trim <- stroke |> filter(!id %in% res$infl_flagged$id)
res$pref_trim <- coxph(formula(pref), data = stroke_trim)
res$n_trim <- nrow(stroke_trim)

tid <- function(m) broom::tidy(m, conf.int = TRUE) |>
  mutate(hr = exp(estimate), hr_lcl = exp(conf.low), hr_ucl = exp(conf.high))

res$infl_compare <- full_join(
  tid(pref)      |> select(term, b_all = estimate, se_all = std.error,
                           hr_all = hr, lo_all = hr_lcl, hi_all = hr_ucl,
                           p_all = p.value),
  tid(res$pref_trim) |> select(term, b_trim = estimate, se_trim = std.error,
                               hr_trim = hr, lo_trim = hr_lcl, hi_trim = hr_ucl,
                               p_trim = p.value),
  by = "term"
) |>
  mutate(diff_log_hazard = b_trim - b_all,
         pct_change      = 100 * (b_trim - b_all) / abs(b_all),
         flag_20pct      = abs(pct_change) >= 20)

res$infl_fit_compare <- tibble(
  model = c("All observations", paste0("Excluding ", res$n_flagged, " influential")),
  n = c(nrow(stroke), res$n_trim),
  events = c(sum(stroke$status), sum(stroke_trim$status)),
  loglik = c(pref$loglik[2], res$pref_trim$loglik[2]),
  aic = c(AIC(pref), AIC(res$pref_trim)),
  concordance = c(summary(pref)$concordance[1],
                  summary(res$pref_trim)$concordance[1])
)

# ============================================================================
# 9. MODEL ADEQUACY
# ============================================================================
res$zph <- purrr::set_names(
  purrr::map(c("km", "rank", "identity", "log"),
             ~ cox.zph(pref, transform = .x)),
  c("KM", "rank", "identity", "log"))
res$zph_tab <- purrr::imap(res$zph, function(z, nm)
  as_tibble(z$table, rownames = "term") |> mutate(transform = nm, .before = 1)) |>
  purrr::list_rbind()

res$resid <- tibble(
  id = stroke$id, time = stroke$dur_month, status = stroke$status, lp = lp,
  martingale = residuals(pref, type = "martingale"),
  deviance = residuals(pref, type = "deviance")) |>
  mutate(cox_snell = status - martingale)

cs_fit <- survfit(Surv(res$resid$cox_snell, res$resid$status) ~ 1, ctype = 1)
res$cs_curve <- tibble(cs = cs_fit$time, cumhaz = cs_fit$cumhaz)

dfb <- residuals(pref, type = "dfbeta"); colnames(dfb) <- names(coef(pref))
res$dfbeta <- as_tibble(dfb) |> mutate(id = stroke$id, .before = 1)

gof_gb <- function(m, dat, G = 10) {
  l <- predict(m, type = "lp")
  d <- dat |> mutate(grp = factor(cut(l, quantile(l, seq(0, 1, length.out = G + 1)),
                                      include.lowest = TRUE, labels = FALSE)))
  a <- anova(m, coxph(update(formula(m), ~ . + grp), data = d))
  tibble(groups = G, df = a$Df[2], chisq = a$Chisq[2], p = a$`Pr(>|Chi|)`[2])
}
res$gof <- gof_gb(pref, stroke, G = 10)

saveRDS(res, here::here("results", "analysis_objects.rds"))

cat("\n=== SECTIONS 5-9 COMPLETE (revised data) ===\n")
cat("\n-- interaction screen --\n"); print(as.data.frame(res$int_screen), digits = 3)
cat("\n-- preferred model:", best_int, "--\n"); print(res$pref_anova)
cat("\n"); print(res$tidy_pref |> select(term, estimate, std.error, statistic,
                                         p.value, hr, hr_lcl, hr_ucl) |>
                  as.data.frame(), digits = 3)
cat("\nconcordance:", round(res$pref_concordance[1], 3), " AIC:", round(AIC(pref), 1), "\n")
cat("\n-- GCS slope within hf_ihd --\n"); print(as.data.frame(res$slopes), digits = 3)
cat("\n-- HR for hf_ihd at values of GCS --\n"); print(as.data.frame(res$hr_hf_at), digits = 3)
cat("\ncrossover GCS =", round(res$hf_crossover, 2), "\n")
cat("\n-- risk score --\n"); print(res$risk_summary)
cat("quartile cuts:", round(res$risk_quartile_cuts, 3), "\n")
cat("modified risk score median:", round(res$mod_risk_median, 4), "\n")
cat("\n-- influence: cutoff", round(cut_3sd, 4), "flags", res$n_flagged, "patients --\n")
print(as.data.frame(res$infl_flagged), digits = 3)
cat("\n-- with vs without --\n")
print(res$infl_compare |> select(term, b_all, b_trim, diff_log_hazard, pct_change,
                                 flag_20pct, hr_all, hr_trim) |>
        as.data.frame(), digits = 3)
print(as.data.frame(res$infl_fit_compare), digits = 4)
cat("\n-- PH --\n"); print(res$zph$KM)
print(res$zph_tab |> filter(term == "GLOBAL") |> as.data.frame(), digits = 3)
cat("\n-- GOF --\n"); print(as.data.frame(res$gof), digits = 3)
cat("\n-- mfp --\n"); print(res$fp_formula); print(as.data.frame(res$fp_vs_c), digits = 6)
cat("\n-- quartile scale check --\n"); print(as.data.frame(res$quartile_check), digits = 3)
