* Basic setup
clear all
cap set more off
cap set trace off 
cap log close
set matsize 11000
set seed 3065775

* Centralization 
insheet using dump/centralization.csv, comma clear
replace centralization = -centralization
tempfile central
save `central', replace

* Paths
foreach grp in "race" "gender" {
	foreach model in "log_dif_binary" "industry_rfe_binary"  {

		*** 1) Insheet grades
		insheet using dump/ranking_results_`model'_`grp'.csv, comma clear
		gen grade = grades_lamb025

		keep obs_idx grade post_mean_beta pmean_sq
		tempfile grades
		tab grade
		save `grades', replace

		di "Average posteriors for `grp' `model"
		table grade, c(mean post_mean_beta)

		*** 2) Insheet names
		insheet using data/theta_estimates_`grp'.csv, comma clear
		gen obs_idx = _n
		qui merge 1:1 obs_idx using `grades', nogen

		* Centralization
		di "Centralization metrics for `grp' `model'"
		merge 1:1 firm_id using `central', nogen keep(3)
		table grade, c(mean centralization)

		* Variance estimate
		qui su log_dif
		local theta_var = r(Var)
		gen se2 = log_dif_se^2
		su se2
		local varest = `theta_var' - r(mean)

		*** Collapse to grades level
		gen post_mean_beta_sq = post_mean_beta^2 
		collapse (mean) log_dif post_mean_beta pmean_sq (sum) se2 tosq = post_mean_beta_sq postsum = post_mean_beta sq_sum = pmean_sq (count) nfirms=firm_id, by(grade)

		gen mean_var = se2/nfirms^2

		qui su log_dif [aw=nfirms], d 
		local wvar = r(Var)
		qui su mean_var [aw=nfirms], d 
		local sdest = (`wvar' - r(mean))^0.5

		qui total nfirms
		local F = _b[nfirms]
		di `F'

		capture drop tmp
		gen tmp = nfirms*post_mean_beta
		local summer = 0
		local ng = _N
		foreach i of numlist 1/`ng' {
			foreach j of numlist `i'/`ng' {
				if `i' != `j' {
					qui su tmp if _n == `i'
					local m1 = r(mean)
					qui su tmp if _n == `j'
					local m2 = r(mean)
					local summer = `summer' + `m1'*`m2'
				}
			}
		}

		capture drop e_tbar_sq
		gen e_tbar_sq = (sq_sum + postsum^2 - tosq)/(nfirms^2)
		qui replace e_tbar_sq = pmean_sq if e_tbar_sq == .
		capture drop tmp
		gen tmp = nfirms*(`F'-nfirms)*e_tbar_sq
		qui total tmp
		local summer2 = _b[tmp]

		local ebvar = 1/(`F'*(`F'-1))*`summer2' - 2/(`F'*(`F'-1))*`summer'
		local ebvar = `ebvar'*(`F'-1)/`F'
		di "Between grade var: `grp' `model'"
		di "between var " `ebvar'^0.5
		di "overall var " `varest'^0.5
		di "share " `ebvar'/`varest'
	}
}