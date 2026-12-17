# ============================================================================
# 17_dma_review_response_analyses.R
# Confounding, replication and effect-modification analyses for the
# DMA--uric acid paper.
#
#  1  Graded dietary and lifestyle adjustment (seafood, protein, alcohol,
#     physical activity) and the combined seafood + protein + alcohol +
#     arsenobetaine "acid test" model
#  2  Mediation with survey-bootstrap CIs on the indirect effect, b-path SE/p,
#     and the b-path adjusted for mediator--outcome confounders
#  3  Out-of-sample replication: the six non-discovery cycles pooled, plus
#     leave-one-cycle-out and drop-2017-18 temporal-trend checks
#  4  Race x DMA interaction (joint test) and six-level race/ethnicity domain
#     estimation, which identifies non-Hispanic Asian separately for 2011-2018
#  5  E-value for the dietary-adjusted estimate
#
# Requires: dma_uric_acid_outputs/dma_multicycle_harmonised_aug.rds
#           (from scripts 16 and 16b).
# Output:   dma_uric_acid_outputs/review_response_results.rds
#           dma_uric_acid_outputs/review_*.csv
# ============================================================================

suppressMessages({
  library(tidyverse); library(survey); library(broom); library(meta)
})

REPO_DIR <- getwd()
DATA <- file.path(REPO_DIR, "dma_uric_acid_outputs", "dma_multicycle_harmonised_aug.rds")
TBL  <- file.path(REPO_DIR, "dma_uric_acid_outputs")
dir.create(TBL, showWarnings = FALSE, recursive = TRUE)
stopifnot(file.exists(DATA))
set.seed(29)

options(survey.lonely.psu = "adjusted", survey.adjust.domain.lonely = TRUE)
dat <- readRDS(DATA)
a <- dat %>% filter(analytic == TRUE)
a$cycle <- factor(a$cycle)
cat(sprintf("Analytic n = %d\n", nrow(a)))

mkdes <- function(d) svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA,
                               weights = ~WTSA2YR, nest = TRUE, data = d)

# pooled primary form (cycle-adjusted) -- matches the manuscript 0.124 baseline
base_rhs <- "log_URXUDMA + RIDAGEYR + female + race3 + INDFMPIR + BMXBMI + smoker + cycle"
base_form <- as.formula(paste("LBXSUA ~", base_rhs))

getb <- function(mod) {
  t <- tidy(mod, conf.int = TRUE) %>% filter(term == "log_URXUDMA")
  c(beta = t$estimate, lo = t$conf.low, hi = t$conf.high, p = t$p.value)
}

results <- list()

# ============================================================================
# B1  Dietary / lifestyle adjusted models
# ============================================================================
cat("\n===== B1: dietary / lifestyle adjustment =====\n")

# helper: complete-case subset on extra vars, recompute SAME-SAMPLE baseline,
# then add the extra term(s); return both for honest attenuation.
adj_model <- function(extra_terms, need_vars, label) {
  d <- a %>% filter(if_all(all_of(need_vars), ~ !is.na(.)))
  des <- mkdes(d)
  b0 <- getb(svyglm(base_form, design = des))                    # same-sample base
  f1 <- as.formula(paste("LBXSUA ~", base_rhs, "+", extra_terms))
  b1 <- getb(svyglm(f1, design = des))
  atten <- 1 - b1["beta"] / b0["beta"]
  cat(sprintf("%-34s n=%5d  base=%.3f -> adj=%.3f (%.3f,%.3f) p=%.2g  atten=%.0f%%\n",
              label, nrow(d), b0["beta"], b1["beta"], b1["lo"], b1["hi"], b1["p"], 100*atten))
  tibble(model = label, n = nrow(d), base_beta = b0["beta"],
         adj_beta = b1["beta"], lo = b1["lo"], hi = b1["hi"], p = b1["p"],
         attenuation_pct = 100 * atten)
}

b1 <- bind_rows(
  adj_model("seafood_freq",  "seafood_freq", "+ Seafood frequency (30-day)"),
  adj_model("any_seafood",   "any_seafood",  "+ Any seafood (binary)"),
  adj_model("protein_g2",    "protein_g2",   "+ Dietary protein"),
  adj_model("alcohol_g",     "alcohol_g",    "+ Alcohol (dietary recall)"),
  adj_model("pa_meets2",     "pa_meets2",    "+ Physical activity (meets guideline)"),
  adj_model("seafood_freq + protein_g2 + alcohol_g",
            c("seafood_freq","protein_g2","alcohol_g"),
            "+ Seafood + protein + alcohol"),
  adj_model("seafood_freq + protein_g2 + alcohol_g + log_URXUAB",
            c("seafood_freq","protein_g2","alcohol_g","log_URXUAB"),
            "+ Seafood + protein + alcohol + arsenobetaine (acid test)")
)
# exclusion of urate-lowering therapy users
{
  d <- a %>% filter(on_ult2 == 0)
  des <- mkdes(d); b <- getb(svyglm(base_form, design = des))
  cat(sprintf("%-34s n=%5d  beta=%.3f (%.3f,%.3f) p=%.2g  [ULT users excluded=%d]\n",
              "Exclude ULT users", nrow(d), b["beta"], b["lo"], b["hi"], b["p"],
              sum(a$on_ult2, na.rm = TRUE)))
  b1 <- bind_rows(b1, tibble(model = "Exclude urate-lowering therapy users",
                             n = nrow(d), base_beta = NA, adj_beta = b["beta"],
                             lo = b["lo"], hi = b["hi"], p = b["p"], attenuation_pct = NA))
}
write_csv(b1, file.path(TBL, "review_dietary_models.csv"))
results$B1_dietary <- b1

# ============================================================================
# B2  Mediation with bootstrap CIs + mediator-outcome confounding
# ============================================================================
cat("\n===== B2: mediation with bootstrap CIs =====\n")

boot_nie <- function(d, mediator, extra_b = NULL, B = 1000) {
  d <- d %>% filter(!is.na(.data[[mediator]]))
  des <- mkdes(d)
  rep <- as.svrepdesign(des, type = "subbootstrap", replicates = B)
  tot_f <- base_form
  b_terms <- if (is.null(extra_b)) mediator else paste(mediator, "+", paste(extra_b, collapse = " + "))
  dir_f <- as.formula(paste("LBXSUA ~", base_rhs, "+", b_terms))
  # point estimates (survey-weighted)
  te  <- coef(svyglm(tot_f, design = des))["log_URXUDMA"]
  dm  <- svyglm(dir_f, design = des)
  nde <- coef(dm)["log_URXUDMA"]
  nie <- te - nde
  bpath <- tidy(dm) %>% filter(term == mediator)
  # bootstrap NIE and proportion mediated via replicate weights (glm == svyglm point est).
  # Stash replicate weights as a data column so glm's model.frame can resolve them
  # (the `weights` arg is evaluated in `data` then the formula env, not the closure).
  wr <- withReplicates(rep, function(w, dd) {
    dd$.bw <- as.numeric(w)
    te_  <- coef(glm(tot_f, data = dd, weights = .bw))["log_URXUDMA"]
    nde_ <- coef(glm(dir_f, data = dd, weights = .bw))["log_URXUDMA"]
    c(NIE = unname(te_ - nde_), PM = unname((te_ - nde_) / te_))
  })
  est <- coef(wr); se <- SE(wr)
  list(te = unname(te), nde = unname(nde), nie = unname(nie),
       nie_se = se["NIE"], nie_lo = est["NIE"] - 1.96*se["NIE"], nie_hi = est["NIE"] + 1.96*se["NIE"],
       pm = unname(nie/te), pm_se = se["PM"],
       pm_lo = est["PM"] - 1.96*se["PM"], pm_hi = est["PM"] + 1.96*se["PM"],
       bpath = bpath$estimate, bpath_se = bpath$std.error, bpath_p = bpath$p.value, n = nrow(d))
}

med_ggt  <- boot_nie(a, "log_GGT")
med_egfr <- boot_nie(a, "eGFR")
# b-path adjusted for mediator-outcome confounders (alcohol + adiposity already has BMI)
med_ggt_adj <- boot_nie(a %>% filter(!is.na(alcohol_g)), "log_GGT", extra_b = "alcohol_g")

prn_med <- function(m, nm) cat(sprintf(
  "%-12s n=%d  NIE=%.4f (95%% CI %.4f,%.4f) p~%s  PM=%.1f%% (%.1f,%.1f)  b-path=%.3f (SE %.3f, p=%.2g)\n",
  nm, m$n, m$nie, m$nie_lo, m$nie_hi,
  ifelse(m$nie_lo>0 | m$nie_hi<0, "<.05", "n.s."),
  100*m$pm, 100*m$pm_lo, 100*m$pm_hi, m$bpath, m$bpath_se, m$bpath_p))
prn_med(med_ggt, "GGT")
prn_med(med_egfr, "eGFR")
prn_med(med_ggt_adj, "GGT+alc")

results$B2_mediation <- list(ggt = med_ggt, egfr = med_egfr, ggt_alc_adj = med_ggt_adj)
med_tab <- tibble(
  pathway = c("GGT (oxidative stress)", "eGFR (renal)", "GGT, b-path adj. alcohol"),
  n = c(med_ggt$n, med_egfr$n, med_ggt_adj$n),
  total_effect = c(med_ggt$te, med_egfr$te, med_ggt_adj$te),
  NIE = c(med_ggt$nie, med_egfr$nie, med_ggt_adj$nie),
  NIE_lo = c(med_ggt$nie_lo, med_egfr$nie_lo, med_ggt_adj$nie_lo),
  NIE_hi = c(med_ggt$nie_hi, med_egfr$nie_hi, med_ggt_adj$nie_hi),
  prop_med = c(med_ggt$pm, med_egfr$pm, med_ggt_adj$pm),
  PM_lo = c(med_ggt$pm_lo, med_egfr$pm_lo, med_ggt_adj$pm_lo),
  PM_hi = c(med_ggt$pm_hi, med_egfr$pm_hi, med_ggt_adj$pm_hi),
  b_path = c(med_ggt$bpath, med_egfr$bpath, med_ggt_adj$bpath),
  b_path_se = c(med_ggt$bpath_se, med_egfr$bpath_se, med_ggt_adj$bpath_se),
  b_path_p = c(med_ggt$bpath_p, med_egfr$bpath_p, med_ggt_adj$bpath_p))
write_csv(med_tab, file.path(TBL, "review_mediation_bootstrap.csv"))

# ============================================================================
# B3  Replication de-entanglement + temporal trend robustness
# ============================================================================
cat("\n===== B3: replication / temporal de-entanglement =====\n")

cyc_form <- LBXSUA ~ log_URXUDMA + RIDAGEYR + female + race3 + INDFMPIR + BMXBMI + smoker
cycle_est <- a %>% group_by(cycle) %>% group_modify(~{
  m <- svyglm(cyc_form, design = mkdes(.x))
  t <- tidy(m) %>% filter(term == "log_URXUDMA")
  tibble(beta = t$estimate, se = t$std.error, n = nrow(.x))
}) %>% ungroup()
print(cycle_est)

# pooled over the SIX non-discovery cycles (exclude 2017-2018)
nond <- cycle_est %>% filter(cycle != "2017-2018")
ma_nond <- metagen(TE = nond$beta, seTE = nond$se, sm = "MD", method.tau = "REML",
                   common = FALSE, random = TRUE)
cat(sprintf("\nReplication (6 non-discovery cycles): beta = %.3f (95%% CI %.3f,%.3f), I2=%.1f%%\n",
            ma_nond$TE.random, ma_nond$lower.random, ma_nond$upper.random, ma_nond$I2*100))
disc <- cycle_est %>% filter(cycle == "2017-2018")
cat(sprintf("Discovery cycle 2017-2018: beta = %.3f (SE %.3f)\n", disc$beta, disc$se))

# temporal trend: full vs drop-2017-18 vs leave-one-cycle-out
a$cycle_midyear <- as.numeric(substr(as.character(a$cycle), 1, 4)) + 0.5
trend_form <- LBXSUA ~ log_URXUDMA * cycle_midyear + RIDAGEYR + female + race3 +
                       INDFMPIR + BMXBMI + smoker
get_trend <- function(d) {
  m <- svyglm(trend_form, design = mkdes(d))
  t <- tidy(m) %>% filter(term == "log_URXUDMA:cycle_midyear")
  c(beta = t$estimate, p = t$p.value)
}
tr_full <- get_trend(a)
tr_drop <- get_trend(a %>% filter(cycle != "2017-2018"))
cat(sprintf("\nTrend full (7 cyc):       beta=%.4f p=%.4f\n", tr_full["beta"], tr_full["p"]))
cat(sprintf("Trend drop 2017-2018:     beta=%.4f p=%.4f\n", tr_drop["beta"], tr_drop["p"]))
loco <- map_dfr(levels(a$cycle), function(cc) {
  tt <- get_trend(a %>% filter(cycle != cc))
  tibble(dropped = cc, trend_beta = tt["beta"], trend_p = tt["p"])
})
cat("\nLeave-one-cycle-out temporal trend:\n"); print(loco)

results$B3 <- list(cycle_est = cycle_est,
                   repl_nondiscovery = list(beta = ma_nond$TE.random,
                     lo = ma_nond$lower.random, hi = ma_nond$upper.random, I2 = ma_nond$I2),
                   discovery = disc, trend_full = tr_full, trend_drop = tr_drop, loco = loco)
write_csv(loco, file.path(TBL, "review_temporal_loco.csv"))
write_csv(cycle_est, file.path(TBL, "review_cycle_estimates.csv"))

# ============================================================================
# B4  Race x DMA interaction (joint) + finer race6
# ============================================================================
cat("\n===== B4: race interaction + race6 =====\n")
des_all <- mkdes(a)
m_race <- svyglm(LBXSUA ~ log_URXUDMA * race3 + RIDAGEYR + female + INDFMPIR +
                   BMXBMI + smoker, design = des_all)
race_joint <- regTermTest(m_race, ~ log_URXUDMA:race3)
cat(sprintf("Race3 x DMA joint interaction: F p = %.3f\n", race_joint$p[1]))
print(tidy(m_race) %>% filter(grepl("log_URXUDMA:race3", term)) %>% select(term, estimate, p.value))

# race6 in 2011-2018 (NH Asian available)
a6 <- a %>% filter(cycle %in% c("2011-2012","2013-2014","2015-2016","2017-2018"),
                   !is.na(race6lab))
a6$race6lab <- factor(a6$race6lab)
a6$race6lab <- relevel(a6$race6lab, ref = "NH White")
des6 <- mkdes(a6)
m_r6 <- svyglm(LBXSUA ~ log_URXUDMA + race6lab + RIDAGEYR + female + INDFMPIR +
                 BMXBMI + smoker, design = des6)
cat(sprintf("\nrace6-adjusted main DMA beta (2011-2018, n=%d): %.3f\n",
            nrow(a6), coef(m_r6)["log_URXUDMA"]))
# stratum-specific formula drops race3 (constant within a race stratum).
# Use domain estimation (subset of the design object, NOT a re-subset of data) so
# the survey variance is correct and single-PSU strata are handled properly.
strat_form <- LBXSUA ~ log_URXUDMA + RIDAGEYR + female + INDFMPIR + BMXBMI + smoker
strat_beta <- function(grp) {
  m <- tryCatch(svyglm(strat_form, design = subset(des6, race6lab == grp)),
                error = function(e) NULL)
  if (is.null(m)) return(NULL)
  tidy(m) %>% filter(term == "log_URXUDMA")
}
ta <- strat_beta("NH Asian")
if (!is.null(ta))
  cat(sprintf("NH Asian stratum (n=%d): DMA beta = %.3f (SE %.3f, p=%.3f)\n",
              sum(a6$race6lab == "NH Asian"), ta$estimate, ta$std.error, ta$p.value))
race6_strata <- map_dfr(levels(a6$race6lab), function(g) {
  t <- strat_beta(g)
  if (is.null(t)) tibble(race6lab=g, beta=NA, se=NA, p=NA, n=sum(a6$race6lab==g))
  else tibble(race6lab=g, beta=t$estimate, se=t$std.error, p=t$p.value, n=sum(a6$race6lab==g))
})
cat("\nDMA beta by race6 stratum (2011-2018):\n"); print(race6_strata)
results$B4 <- list(race_joint_p = race_joint$p[1], race6_strata = race6_strata,
                   race6_main_beta = unname(coef(m_r6)["log_URXUDMA"]))
write_csv(race6_strata, file.path(TBL, "review_race6_strata.csv"))

# ============================================================================
# B5  E-value for the seafood/diet-adjusted estimate
# ============================================================================
cat("\n===== B5: E-value for diet-adjusted estimate =====\n")
sd_ua <- sqrt(coef(svyvar(~LBXSUA, des_all))[1])
evalue_cont <- function(beta, lo, sd_out) {
  rr <- exp(0.91 * beta / sd_out); rr_lo <- exp(0.91 * lo / sd_out)
  ev <- function(r){ r <- ifelse(r < 1, 1/r, r); r + sqrt(r*(r-1)) }
  c(rr = rr, E_point = ev(rr), E_lo = ev(rr_lo))
}
acid <- b1 %>% filter(grepl("acid test", model))
ev_acid <- evalue_cont(unname(acid$adj_beta[1]), unname(acid$lo[1]), unname(sd_ua))
cat(sprintf("SD(uric acid) = %.3f\n", sd_ua))
cat(sprintf("Acid-test adjusted beta=%.3f -> RR=%.3f, E-value point=%.2f, CI=%.2f\n",
            acid$adj_beta, ev_acid["rr"], ev_acid["E_point"], ev_acid["E_lo"]))
results$B5_evalue <- list(sd_ua = sd_ua, acid_beta = acid$adj_beta, evalue = ev_acid)

saveRDS(results, file.path(REPO_DIR, "dma_uric_acid_outputs", "review_response_results.rds"))
cat("\n=== Saved data/review_response_results.rds ===\n")
