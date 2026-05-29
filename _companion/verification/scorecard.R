## =====================================================================
## scorecard.R — the auto-generated Replication Scorecard
## KRW (2024) companion.
##
## krw_run_all() re-runs the full distinct-id verification suite at render
## time, grouped by exhibit, reading only shipped artifacts. It is the single
## machine-generated source of the replication scorecard: every "Match" the
## companion claims is recomputed here and tallied PASS/FAIL. krw_scorecard()
## renders the per-exhibit summary; krw_scorecard_detail() the full table.
##
## Depends on verify.R (krw_check, krw_r2, krw_npmle_atoms, krw_grade_pm, ...).
## =====================================================================

local({
  p <- "_companion/verification/verify.R"
  if (!exists("krw_check")) source(if (file.exists(p)) p else file.path("..", p))
})

krw_run_all <- function() {
  reg <- krw_registry()
  ck <- function(group, id, val, label = NULL) {
    x <- krw_check(id, val, reg = reg, label = label); x$Group <- group; x
  }

  ## ---- read artifacts once ----
  t1 <- read.csv("tables/table1.csv", check.names = FALSE)
  bm <- t1[t1$sex == "Male"   & t1$race == "Black", ]
  wm <- t1[t1$sex == "Male"   & t1$race == "White", ]
  bf <- t1[t1$sex == "Female" & t1$race == "Black", ]
  wf <- t1[t1$sex == "Female" & t1$race == "White", ]
  sm <- t1[t1$sex == "", ]
  t2 <- read.csv("tables/table2.csv", check.names = FALSE)
  t3 <- krw_read_headerless("tables/table3.csv")
  f4 <- krw_read_headerless("tables/tableF4.csv")
  rb <- krw_r2("race", "log_dif");  ri <- krw_r2("race", "industry_rfe")
  gb <- krw_r2("gender", "log_dif"); gi <- krw_r2("gender", "industry_rfe")
  atoms <- krw_npmle_atoms("dump/npmle_supp_names.csv", "dump/npmle_names.csv")
  thr <- read.csv("data/theta_estimates_race.csv", check.names = FALSE)
  g_rbl <- read.csv("dump/ranking_results_log_dif_binary_race.csv",       check.names = FALSE)[["grades_lamb0.25"]]
  g_rin <- read.csv("dump/ranking_results_industry_rfe_binary_race.csv",  check.names = FALSE)[["grades_lamb0.25"]]
  rrace_bl  <- "dump/ranking_results_log_dif_binary_race.csv"
  rrace_ind <- "dump/ranking_results_industry_rfe_binary_race.csv"
  pf5 <- "tables/tableF5.csv"; pf6 <- "tables/tableF6.csv"

  rows <- c(
    ## ---- Table 1: names summary ----
    list(
      ck("Table 1 (names)", "t1_bm_contact", bm$contact_rate),
      ck("Table 1 (names)", "t1_wm_contact", wm$contact_rate),
      ck("Table 1 (names)", "t1_bf_contact", bf$contact_rate),
      ck("Table 1 (names)", "t1_wf_contact", wf$contact_rate),
      ck("Table 1 (names)", "t1_bm_apps", bm$n_apps),
      ck("Table 1 (names)", "t1_wm_apps", wm$n_apps),
      ck("Table 1 (names)", "t1_bf_apps", bf$n_apps),
      ck("Table 1 (names)", "t1_wf_apps", wf$n_apps),
      ck("Table 1 (names)", "scale_names_per_group", bm$n_first_names),
      ck("Table 1 (names)", "t1_bm_wald", bm$chi2_stat),
      ck("Table 1 (names)", "t1_wm_wald", wm$chi2_stat),
      ck("Table 1 (names)", "t1_bf_wald", bf$chi2_stat),
      ck("Table 1 (names)", "t1_wf_wald", wf$chi2_stat),
      ck("Table 1 (names)", "t1_bm_wald_p", bm$chi2_pval),
      ck("Table 1 (names)", "t1_bf_wald_p", bf$chi2_pval),
      ck("Table 1 (names)", "t1_sd_total", sm$total_sd),
      ck("Table 1 (names)", "t1_sd_between", sm$between_sd)
    ),
    ## ---- Names deconvolution / grades (Figs 1-3) ----
    list(
      ck("Names Figs 1-3", "names_npmle_mass1", atoms[1]),
      ck("Names Figs 1-3", "names_npmle_mass2", atoms[2]),
      ck("Names Figs 1-3", "names_npmle_mass3", atoms[3]),
      ck("Names Figs 1-3", "names_npmle_gap", 100 * (atoms[2] - atoms[1])),
      ck("Names Figs 1-3", "names_ngrades_l025", krw_unique_grades("dump/ranking_names.csv", "0.25"))
    ),
    ## ---- Table 2: firm summary ----
    list(
      ck("Table 2 (firms)", "t2_n_firms", t2$nfirm[1]),
      ck("Table 2 (firms)", "t2_white_contact", t2$pw[1]),
      ck("Table 2 (firms)", "t2_black_contact", t2$pb[1]),
      ck("Table 2 (firms)", "t2_race_diff", t2$dif[1]),
      ck("Table 2 (firms)", "t2_race_logdiff", t2$log_dif[1]),
      ck("Table 2 (firms)", "t2_race_logdiff_se", t2$log_dif_se[1]),
      ck("Table 2 (firms)", "t2_n_apps", krw_table2_napps()),
      ck("Table 2 (firms)", "t2_n_jobs", krw_table2_njobs()),
      ck("Table 2 (firms)", "t2_male_contact", t2$pw[2]),
      ck("Table 2 (firms)", "t2_female_contact", t2$pb[2]),
      ck("Table 2 (firms)", "t2_gender_logdiff", t2$log_dif[2])
    ),
    ## ---- Table 3: GMM estimates + SEs ----
    list(
      ck("Table 3 (GMM)", "t3_race_ni_beta", t3[1, 1]),
      ck("Table 3 (GMM)", "t3_race_ni_beta_se", t3[2, 1]),
      ck("Table 3 (GMM)", "t3_race_ni_mu", t3[3, 1]),
      ck("Table 3 (GMM)", "t3_race_ni_sigmav", t3[5, 1]),
      ck("Table 3 (GMM)", "t3_race_ni_J", t3[11, 1]),
      ck("Table 3 (GMM)", "t3_race_wi_beta", t3[1, 2]),
      ck("Table 3 (GMM)", "t3_race_wi_sigmaeta", t3[7, 2]),
      ck("Table 3 (GMM)", "t3_race_wi_sigmaxi", t3[9, 2]),
      ck("Table 3 (GMM)", "t3_race_wi_J", t3[11, 2]),
      ck("Table 3 (GMM)", "t3_gender_ni_beta", t3[1, 3]),
      ck("Table 3 (GMM)", "t3_gender_ni_sigmav", t3[5, 3]),
      ck("Table 3 (GMM)", "t3_gender_wi_beta", t3[1, 4]),
      ck("Table 3 (GMM)", "t3_gender_wi_sigmaeta", t3[7, 4]),
      ck("Table 3 (GMM)", "t3_gender_wi_sigmaxi", t3[9, 4]),
      ck("Table 3 (GMM)", "t3b_race_withinshare", t3[16, 2]),
      ck("Table 3 (GMM)", "t3b_gender_withinshare", t3[16, 4])
    ),
    ## ---- Table F4: distribution moments ----
    list(
      ck("Table F4 (moments)", "f4_race_noind_theta_mean", f4[5, 1]),
      ck("Table F4 (moments)", "f4_race_noind_theta_sd", f4[6, 1]),
      ck("Table F4 (moments)", "f4_race_noind_theta_skew", f4[7, 1]),
      ck("Table F4 (moments)", "f4_race_noind_theta_kurt", f4[8, 1]),
      ck("Table F4 (moments)", "f4_race_ind_eta_sd", f4[6, 4]),
      ck("Table F4 (moments)", "f4_race_ind_xi_sd", f4[2, 4]),
      ck("Table F4 (moments)", "f4_race_ind_theta_mean", f4[9, 4]),
      ck("Table F4 (moments)", "f4_race_ind_theta_sd", f4[10, 4]),
      ck("Table F4 (moments)", "f4_gender_noind_theta_mean", f4[5, 7]),
      ck("Table F4 (moments)", "f4_gender_noind_theta_sd", f4[6, 7]),
      ck("Table F4 (moments)", "f4_gender_ind_eta_sd", f4[6, 10]),
      ck("Table F4 (moments)", "f4_gender_ind_xi_sd", f4[2, 10]),
      ck("Table F4 (moments)", "f4_gender_ind_theta_sd", f4[10, 10])
    ),
    ## ---- Headline statistics: DR, tau, R^2, grade counts ----
    list(
      ck("Headline (DR/tau/R2)", "race_baseline_dr",  100 * krw_reporting_stat("race", "log_dif", 0.25, "DR")),
      ck("Headline (DR/tau/R2)", "race_baseline_tau", krw_reporting_stat("race", "log_dif", 0.25, "tau")),
      ck("Headline (DR/tau/R2)", "race_baseline_r2",  100 * rb$R2),
      ck("Headline (DR/tau/R2)", "race_industry_dr",  100 * krw_reporting_stat("race", "industry_rfe", 0.25, "DR")),
      ck("Headline (DR/tau/R2)", "race_industry_tau", krw_reporting_stat("race", "industry_rfe", 0.25, "tau")),
      ck("Headline (DR/tau/R2)", "race_industry_r2",  100 * ri$R2),
      ck("Headline (DR/tau/R2)", "race_industry_tau_l1", krw_reporting_stat("race", "industry_rfe", 1, "tau")),
      ck("Headline (DR/tau/R2)", "gender_baseline_dr",  100 * krw_reporting_stat("gender", "log_dif", 0.25, "DR")),
      ck("Headline (DR/tau/R2)", "gender_baseline_tau", krw_reporting_stat("gender", "log_dif", 0.25, "tau")),
      ck("Headline (DR/tau/R2)", "gender_baseline_r2",  100 * gb$R2),
      ck("Headline (DR/tau/R2)", "gender_industry_dr",  100 * krw_reporting_stat("gender", "industry_rfe", 0.25, "DR")),
      ck("Headline (DR/tau/R2)", "gender_industry_tau", krw_reporting_stat("gender", "industry_rfe", 0.25, "tau")),
      ck("Headline (DR/tau/R2)", "gender_industry_r2",  100 * gi$R2),
      ck("Headline (DR/tau/R2)", "gender_sd_race_compare",  rb$overall_sd),
      ck("Headline (DR/tau/R2)", "gender_sd_biascorrected", gi$overall_sd)
    ),
    ## ---- Grade counts and memberships ----
    list(
      ck("Grades & posteriors", "race_baseline_ngrades",  length(unique(g_rbl))),
      ck("Grades & posteriors", "race_industry_ngrades",  length(unique(g_rin))),
      ck("Grades & posteriors", "gender_baseline_ngrades",  krw_unique_grades("dump/ranking_results_log_dif_binary_gender.csv", "0.25")),
      ck("Grades & posteriors", "gender_industry_ngrades", krw_unique_grades("dump/ranking_results_industry_rfe_binary_gender.csv", "0.25")),
      ck("Grades & posteriors", "race_baseline_worst_n", sum(g_rbl == min(g_rbl))),
      ck("Grades & posteriors", "race_baseline_best_n",  sum(g_rbl == max(g_rbl))),
      ck("Grades & posteriors", "race_industry_worst_n", sum(g_rin == min(g_rin))),
      ck("Grades & posteriors", "race_industry_best_n",  sum(g_rin == max(g_rin))),
      ck("Grades & posteriors", "race_baseline_worst_pm", krw_grade_pm(rrace_bl, "worst")),
      ck("Grades & posteriors", "race_baseline_best_pm",  krw_grade_pm(rrace_bl, "best")),
      ck("Grades & posteriors", "race_industry_worst_pm", krw_grade_pm(rrace_ind, "worst")),
      ck("Grades & posteriors", "race_industry_best_pm",  krw_grade_pm(rrace_ind, "best"))
    ),
    ## ---- Firm headline & scale ----
    list(
      ck("Firm headline & scale", "race_mean_thetahat", mean(thr$log_dif)),
      ck("Firm headline & scale", "race_avg_se", mean(thr$log_dif_se)),
      ck("Firm headline & scale", "race_n_negative", sum(thr$log_dif < 0)),
      ck("Firm headline & scale", "scale_n_firms_graded", nrow(thr)),
      ck("Firm headline & scale", "concl_n_comparisons", choose(nrow(thr), 2)),
      ck("Firm headline & scale", "concl_condorcet_corr", krw_reporting_stat("race", "industry_rfe", 1, "tau"))
    ),
    ## ---- Tables F5/F6: firm-level report cards (named entries) ----
    list(
      ck("Tables F5/F6 (cards)", "f5_genuineparts_theta",             krw_report_card_cell("^Genuine Parts", "log_dif", pf5)),
      ck("Tables F5/F6 (cards)", "f5_genuineparts_postmean_baseline", krw_report_card_cell("^Genuine Parts", "post_mean_beta", pf5)),
      ck("Tables F5/F6 (cards)", "f5_genuineparts_postmean_industry", krw_report_card_cell("^Genuine Parts", "ind_post_mean_beta", pf5)),
      ck("Tables F5/F6 (cards)", "f5_autonation_theta",               krw_report_card_cell("^AutoNation", "log_dif", pf5)),
      ck("Tables F5/F6 (cards)", "f5_autonation_condrank_industry",   krw_report_card_cell("^AutoNation", "grade1_ind", pf5)),
      ck("Tables F5/F6 (cards)", "f5_disney_theta",                   krw_report_card_cell("^Disney", "log_dif", pf5)),
      ck("Tables F5/F6 (cards)", "f5_walmart_theta",                  krw_report_card_cell("^Walmart", "log_dif", pf5)),
      ck("Tables F5/F6 (cards)", "f5_charterspectrum_theta",          krw_report_card_cell("^Charter", "log_dif", pf5)),
      ck("Tables F5/F6 (cards)", "f5_charterspectrum_condrank_baseline", krw_report_card_cell("^Charter", "grade1", pf5)),
      ck("Tables F5/F6 (cards)", "f6_buildersfirstsource_theta",             krw_report_card_cell("^Builders FirstSource", "log_dif", pf6)),
      ck("Tables F5/F6 (cards)", "f6_buildersfirstsource_postmean_baseline", krw_report_card_cell("^Builders FirstSource", "post_mean_beta", pf6)),
      ck("Tables F5/F6 (cards)", "f6_buildersfirstsource_postmean_industry", krw_report_card_cell("^Builders FirstSource", "ind_post_mean_beta", pf6)),
      ck("Tables F5/F6 (cards)", "f6_lkq_theta",                      krw_report_card_cell("^LKQ", "log_dif", pf6)),
      ck("Tables F5/F6 (cards)", "f6_nationwide_theta",               krw_report_card_cell("^Nationwide", "log_dif", pf6)),
      ck("Tables F5/F6 (cards)", "f6_ascena_theta",                   krw_report_card_cell("^Ascena", "log_dif", pf6)),
      ck("Tables F5/F6 (cards)", "f6_ascena_condrank_baseline",       krw_report_card_cell("^Ascena", "grade1", pf6))
    )
  )
  out <- do.call(rbind, rows)
  out
}

## per-exhibit pass-rate summary (rendered as the scorecard)
krw_scorecard <- function(detail = krw_run_all()) {
  st <- gsub("\\s.*$", "", detail$Status)
  grp <- factor(detail$Group, levels = unique(detail$Group))
  agg <- do.call(rbind, lapply(levels(grp), function(g) {
    s <- st[grp == g]
    data.frame(Exhibit = g, Checks = length(s),
               Pass = sum(s == "PASS"), Fail = sum(s == "FAIL"),
               `Pass rate` = sprintf("%.0f%%", 100 * sum(s == "PASS") / length(s)),
               check.names = FALSE)
  }))
  tot <- data.frame(Exhibit = "**TOTAL**", Checks = nrow(detail),
                    Pass = sum(st == "PASS"), Fail = sum(st == "FAIL"),
                    `Pass rate` = sprintf("%.0f%%", 100 * sum(st == "PASS") / nrow(detail)),
                    check.names = FALSE)
  knitr::kable(rbind(agg, tot), align = "lrrrr", row.names = FALSE)
}

## full detail table (every check)
krw_scorecard_detail <- function(detail = krw_run_all()) {
  detail$Status <- vapply(detail$Status, function(s)
    switch(s, PASS = "PASS ✓", FAIL = "FAIL ✗", s), character(1))
  knitr::kable(detail[, c("Group", "Quantity", "Paper", "Replicated", "Delta", "Tol", "Status")],
               align = "llrrrrl", row.names = FALSE)
}
