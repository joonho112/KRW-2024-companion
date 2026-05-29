## Self-test for verify.R — runs from repo root. Exercises every artifact
## type / gotcha and prints a PASS/FAIL table.
source("_companion/verification/verify.R")

t2 <- read.csv("tables/table2.csv", check.names = FALSE)
t3 <- krw_read_headerless("tables/table3.csv")
supp <- scan("dump/npmle_supp_names.csv", quiet = TRUE)
w    <- scan("dump/npmle_names.csv", quiet = TRUE)
low_idx <- which(supp < 0.51)[which.max(w[supp < 0.51])]   # low NPMLE atom

checks <- list(
  krw_check("t2_race_logdiff",        t2$log_dif[1]),                                  # headered CSV
  krw_check("t2_white_contact",       t2$pw[1]),
  krw_check("t2_n_apps",              krw_table2_napps()),                              # swapped col 11
  krw_check("t2_n_jobs",              krw_table2_njobs()),                              # swapped col 12
  krw_check("race_baseline_dr",       100 * krw_reporting_stat("race","log_dif",0.25,"DR")),  # txt + unit
  krw_check("race_industry_tau_l1",   krw_reporting_stat("race","industry_rfe",1,"tau")),
  krw_check("concl_condorcet_corr",   krw_reporting_stat("race","industry_rfe",1,"tau")),
  krw_check("t3_race_wi_beta",        t3[1, 2]),                                        # headerless positional
  krw_check("t3b_race_withinshare",   t3[16, 2]),
  krw_check("names_npmle_mass1",      krw_asin2p(supp[low_idx])),                       # arcsine -> prob
  krw_check("race_baseline_ngrades",  krw_unique_grades("dump/ranking_results_log_dif_binary_race.csv","0.25"))
)
tbl <- do.call(rbind, checks)
print(tbl[, c("id","Paper","Replicated","Delta","Tol","Status")], row.names = FALSE)
pr <- krw_passrate(tbl)
cat("\nSUMMARY:", pr$text, "\n")

## also exercise krw_table() (the render path that hit the align bug)
kt <- do.call(krw_table, c(checks, list(caption = "self-test")))
cat("krw_table() builds OK:", inherits(kt, "knitr_kable"), "\n")
