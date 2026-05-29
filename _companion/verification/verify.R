## =====================================================================
## verify.R — render-time replication-verification helpers
## KRW (2024) code-level companion.
##
## Purpose: compare a value RECOMPUTED from a shipped replication artifact
## against the published ground-truth registry
## (_companion/verification/paper_values.csv), within a per-row tolerance,
## and emit a PASS / FAIL comparison table at render time. This turns the
## companion's "Match" claims from static prose into executed checks.
##
## Dependencies: base R + knitr only (matches the book's knitr engine and
## Appendix A's read.csv style). Source from a chapter with:
##     source("_companion/verification/verify.R")
##
## Author-supplied `replicated` MUST already be on the registry's unit/scale
## (e.g. a DR stored as percent in the registry needs the artifact's
## proportion multiplied by 100 before krw_check()). Readers/transforms
## below cover the known gotchas (headerless CSVs, the table2.csv column-
## label swap, NPMLE arcsine->probability).
## =====================================================================

## ---- path resolution (works whether sourced from repo root or a subdir) ----
.krw_registry_path <- function() {
  cands <- c(
    "_companion/verification/paper_values.csv",
    "../_companion/verification/paper_values.csv",
    "../../_companion/verification/paper_values.csv",
    file.path(getwd(), "_companion/verification/paper_values.csv")
  )
  for (p in cands) if (file.exists(p)) return(normalizePath(p))
  stop("verify.R: paper_values.csv not found from getwd()=", getwd())
}

## ---- registry access ----
krw_registry <- function() {
  read.csv(.krw_registry_path(), stringsAsFactors = FALSE,
           colClasses = "character", check.names = FALSE)
}

# numeric published value for a registry id
krw_pv <- function(id, reg = krw_registry()) {
  row <- reg[reg$id == id, , drop = FALSE]
  if (nrow(row) == 0) stop("verify.R: registry id not found: ", id)
  suppressWarnings(as.numeric(row$paper_value[1]))
}

# per-row tolerance for a registry id
krw_tol <- function(id, reg = krw_registry()) {
  row <- reg[reg$id == id, , drop = FALSE]
  if (nrow(row) == 0) stop("verify.R: registry id not found: ", id)
  suppressWarnings(as.numeric(row$tolerance[1]))
}

## ---- core check: one registry id vs one recomputed value ----
## Returns a one-row data.frame (id, Quantity, Paper, Replicated, Delta,
## Tol, Source, Status). `replicated` must be in the registry's unit.
.krw_fmtnum <- function(x, digits = 4) {
  if (is.na(x)) return(NA_character_)
  if (abs(x - round(x)) < 1e-9) return(format(round(x), scientific = FALSE, trim = TRUE))
  format(round(x, digits), scientific = FALSE, trim = TRUE)
}

krw_check <- function(id, replicated, reg = krw_registry(),
                      label = NULL, digits = 4) {
  row <- reg[reg$id == id, , drop = FALSE]
  if (nrow(row) == 0) stop("verify.R: registry id not found: ", id)
  pv  <- suppressWarnings(as.numeric(row$paper_value[1]))
  tol <- suppressWarnings(as.numeric(row$tolerance[1]))
  rep_num <- suppressWarnings(as.numeric(replicated))
  delta <- rep_num - pv
  status <- if (is.na(pv) || is.na(rep_num)) "n/a"
            else if (is.na(tol)) "no-tol"
            else if (abs(delta) <= tol + 1e-9) "PASS" else "FAIL"
  data.frame(
    id         = id,
    Quantity   = if (is.null(label)) row$quantity[1] else label,
    Paper      = row$paper_value[1],
    Replicated = .krw_fmtnum(rep_num, digits),
    Delta      = if (is.na(rep_num) || is.na(pv)) NA_character_ else .krw_fmtnum(delta, digits),
    Tol        = row$tolerance[1],
    Source     = row$likely_artifact[1],
    Status     = status,
    stringsAsFactors = FALSE
  )
}

## ---- render a list of krw_check() rows as a kable table ----
krw_table <- function(..., caption = NULL, show_source = TRUE) {
  rows <- do.call(rbind, list(...))
  rows$Status <- vapply(rows$Status, function(s) {
    switch(s, PASS = "PASS ✓", FAIL = "FAIL ✗",
           `n/a` = "n/a", `no-tol` = "no-tol", s)
  }, character(1))
  cols <- c("Quantity", "Paper", "Replicated", "Delta", "Tol",
            if (show_source) "Source", "Status")
  align_map <- c(Quantity = "l", Paper = "r", Replicated = "r",
                 Delta = "r", Tol = "r", Source = "l", Status = "l")
  knitr::kable(rows[, cols], align = unname(align_map[cols]),
               row.names = FALSE, caption = caption)
}

## ---- pass-rate summary (for the Replication Scorecard) ----
krw_passrate <- function(rows) {
  s <- gsub("\\s.*$", "", rows$Status)
  n <- sum(s %in% c("PASS", "FAIL"))
  np <- sum(s == "PASS")
  list(n = n, pass = np, fail = n - np,
       pct = if (n > 0) 100 * np / n else NA_real_,
       text = if (n > 0) sprintf("%d/%d checks PASS (%.0f%%)", np, n, 100*np/n) else "no numeric checks")
}

## =====================================================================
## artifact readers / transforms (cover known artifact gotchas)
## =====================================================================

## headerless CSV -> data.frame indexed by POSITION (V1, V2, ...).
## Use for table3.csv (17x4), tableF4.csv, theta_estimates_matlab_*, Pi_*,
## posteriors_*, g_*. Index as m[row, col].
krw_read_headerless <- function(path) {
  read.csv(path, header = FALSE, stringsAsFactors = FALSE)
}

## arcsine (variance-stabilized) value -> contact probability p = sin^2(theta).
## NPMLE/spline name supports (dump/npmle_supp_names.csv) are on this scale.
krw_asin2p <- function(x) sin(x)^2

## extract NPMLE mass points (atoms) from a support file + weight file.
## Keeps support points with weight > min_weight, transforms to the probability
## scale, and clusters points within `gap` into atoms (weighted-mean location).
## Returns the atom locations sorted ascending. For dump/npmle_supp_names.csv +
## dump/npmle_names.csv this returns ~c(0.226, 0.245, 0.257) (paper: 0.226/0.244/0.260).
krw_npmle_atoms <- function(supp_path, weight_path, transform = krw_asin2p,
                            min_weight = 0.02, gap = 0.005) {
  supp <- scan(supp_path, quiet = TRUE)
  w    <- scan(weight_path, quiet = TRUE)
  p <- if (is.null(transform)) supp else transform(supp)
  keep <- w > min_weight
  p <- p[keep]; w <- w[keep]
  o <- order(p); p <- p[o]; w <- w[o]
  cl <- cumsum(c(TRUE, diff(p) > gap))
  unname(vapply(split(seq_along(p), cl),
                function(ix) sum(p[ix] * w[ix]) / sum(w[ix]), numeric(1)))
}

## table2.csv has its njobs / napps column LABELS swapped (sumstats.do:50-51):
## the column labelled `njobs` holds applications (78,910); `napps` holds jobs
## (10,453). These accessors return the CORRECT quantity regardless of label,
## by POSITION (apps = col 11, jobs = col 12). row: 1 = race, 2 = gender.
krw_table2_napps <- function(path = "tables/table2.csv", row = 1) {
  d <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  as.numeric(d[row, 11])   # column labelled 'njobs' = true applications
}
krw_table2_njobs <- function(path = "tables/table2.csv", row = 1) {
  d <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  as.numeric(d[row, 12])   # column labelled 'napps' = true jobs
}

## parse tables/reporting_statistics.txt.
## Blocks: "Stats for {group} {model}:" then "Lambda {lam} DR {dr} tau {tau}".
## group in {race, gender}; model in {log_dif (=baseline), industry_rfe (=industry)};
## lambda in {0.25, 1}; stat in {DR, tau}. Returns the raw value (DR is a
## PROPORTION here; multiply by 100 to compare against a registry percent).
krw_reporting_stat <- function(group, model, lambda, stat = c("DR", "tau"),
                               path = "tables/reporting_statistics.txt") {
  stat <- match.arg(stat)
  lines <- readLines(path, warn = FALSE)
  hdr <- sprintf("Stats for %s %s:", group, model)
  i <- which(trimws(lines) == hdr)
  if (length(i) == 0) stop("verify.R: block not found: ", hdr)
  blk <- lines[(i[1] + 1):min(i[1] + 3, length(lines))]
  lam_str <- format(lambda)
  pat <- sprintf("^Lambda\\s+%s\\s+DR\\s+([0-9.]+)\\s+tau\\s+([0-9.]+)",
                 gsub("\\.", "\\\\.", lam_str))
  hit <- regmatches(blk, regexec(pat, trimws(blk)))
  hit <- hit[vapply(hit, length, integer(1)) == 3]
  if (length(hit) == 0) stop("verify.R: Lambda ", lam_str, " not found in block ", hdr)
  as.numeric(hit[[1]][if (stat == "DR") 2 else 3])
}

## convenience: number of distinct grades at a given lambda in a ranking dump
## (e.g. krw_unique_grades("dump/ranking_results_log_dif_binary_race.csv", "0.25"))
krw_unique_grades <- function(path, lambda) {
  d <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  col <- paste0("grades_lamb", lambda)
  if (!col %in% names(d)) stop("verify.R: column not found: ", col)
  length(unique(d[[col]]))
}

## average posterior-mean contact penalty for the worst (grade 1 = most biased)
## or best (highest grade number) grade at a given lambda, from a ranking dump.
## Groups `post_mean_beta` by grade. which = "worst" | "best".
krw_grade_pm <- function(path, which = c("worst", "best"),
                         lambda = "0.25", col = "post_mean_beta") {
  which <- match.arg(which)
  d <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  g <- as.numeric(d[[paste0("grades_lamb", lambda)]])
  ag <- tapply(d[[col]], g, mean)
  grades <- as.numeric(names(ag))
  unname(if (which == "worst") ag[which.min(grades)] else ag[which.max(grades)])
}

## firm-level report-card cell from tables/tableF5.csv (race) / tableF6.csv (gender).
## Matches firm_name by regex `firm_pattern` (first hit) and returns numeric `column`.
## Columns of interest: log_dif (theta-hat), post_mean_beta / ind_post_mean_beta
## (baseline / industry posterior mean), grade1 / grade1_ind (baseline / industry
## Condorcet rank at lambda = 1). These report-card tables HAVE headers (unlike
## table3.csv / tableF4.csv), so read.csv with the default header = TRUE is correct.
krw_report_card_cell <- function(firm_pattern, column, path) {
  d <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  hit <- which(grepl(firm_pattern, d$firm_name, ignore.case = TRUE))
  if (length(hit) == 0) stop("verify.R: no firm matches '", firm_pattern, "' in ", path)
  as.numeric(d[[column]][hit[1]])
}

## recompute the between-grade R^2 = share of true-theta variance explained by
## the lambda=0.25 grades, plus the bias-corrected overall SD and between-grade
## SD. This is an exact R port of code/rsquared.do (verified to reproduce the
## paper's 25/70/44/38 percent and SD 0.069/0.194/0.034), using ONLY shipped
## artifacts (no Stata): data/theta_estimates_{grp}.csv (log_dif, log_dif_se)
## and dump/ranking_results_{model}_binary_{grp}.csv (grades_lamb0.25,
## post_mean_beta, pmean_sq). grp in {race,gender}; model in {log_dif,industry_rfe}.
## Returns list(grades, between_sd, overall_sd, R2). R2 is a proportion
## (multiply by 100 for the registry's percent ids).
krw_r2 <- function(grp, model, theta_path = NULL, ranking_path = NULL) {
  if (is.null(theta_path))   theta_path   <- sprintf("data/theta_estimates_%s.csv", grp)
  if (is.null(ranking_path)) ranking_path <- sprintf("dump/ranking_results_%s_binary_%s.csv", model, grp)
  th <- read.csv(theta_path,   check.names = FALSE)
  gr <- read.csv(ranking_path, check.names = FALSE)
  th$obs_idx <- seq_len(nrow(th))
  gcol <- if ("grades_lamb0.25" %in% names(gr)) "grades_lamb0.25" else "grades_lamb025"
  gr$grade <- gr[[gcol]]
  m <- merge(th[, c("obs_idx", "log_dif", "log_dif_se")],
             gr[, c("obs_idx", "grade", "post_mean_beta", "pmean_sq")], by = "obs_idx")
  varest <- var(m$log_dif) - mean(m$log_dif_se^2)          # bias-corrected Var(theta)
  ag <- do.call(rbind, lapply(split(m, m$grade), function(d) data.frame(
    nfirms = nrow(d), postmean = mean(d$post_mean_beta),
    postsum = sum(d$post_mean_beta), tosq = sum(d$post_mean_beta^2),
    sq_sum = sum(d$pmean_sq))))
  F <- sum(ag$nfirms); tmp <- ag$nfirms * ag$postmean; ng <- nrow(ag)
  summer <- 0
  for (i in seq_len(ng)) for (j in i:ng) if (i != j) summer <- summer + tmp[i] * tmp[j]
  e_tbar_sq <- (ag$sq_sum + ag$postsum^2 - ag$tosq) / (ag$nfirms^2)
  summer2 <- sum(ag$nfirms * (F - ag$nfirms) * e_tbar_sq)
  ebvar <- ((1 / (F * (F - 1))) * summer2 - (2 / (F * (F - 1))) * summer) * (F - 1) / F
  list(grades = ng, between_sd = sqrt(ebvar), overall_sd = sqrt(varest), R2 = ebvar / varest)
}
