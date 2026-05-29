*** Output results and grades

* Basic setup
clear all
cap set more off
cap set trace off 
cap log close
set matsize 11000
set seed 3065775

foreach grp in "race" "gender" {
	* Firm names
	insheet using dump/formatted_firm_names.csv, comma clear
	rename firm_code firm_name
	tempfile firmnames
	save `firmnames', replace

	* Load the binary grades
	insheet using dump/ranking_results_log_dif_binary_`grp'.csv, comma clear
	keep obs_idx grades_lamb025 grades_lamb1 post_mean_beta lci uci
	rename grades_lamb025 grade25 
	rename grades_lamb1 grade1

	tempfile binary
	save `binary', replace

	* Load the industry grades grades
	insheet using dump/ranking_results_industry_rfe_binary_`grp'.csv, comma clear
	keep obs_idx grades_lamb025 grades_lamb1 post_mean_beta lci uci
	rename grades_lamb025 grade25_ind 
	rename grades_lamb1 grade1_ind
	foreach var of varlist post_mean_beta lci uci{
		rename `var' ind_`var'
	}

	tempfile industry
	save `industry', replace

	* Insheet and merge to estimates
	insheet using data/theta_estimates_`grp'.csv, comma clear
	gen obs_idx = _n
	qui merge 1:1 obs_idx using `binary', nogen
	qui merge 1:1 obs_idx using `industry', nogen

	gsort -log_dif
	gen firm_code = _n
	sort grade1

	foreach var of varlist grade* {
		replace `var' = `var' 
	}

	* Add firm names
	merge 1:1 firm_id using `firmnames', nogen keep(3)

	keep firm_name sic_grouped_code napps pw pw_se pb pb_se log_dif log_dif_se post_mean_beta lci uci grade25 grade1 ind_post_mean_beta ind_lci ind_uci grade25_ind grade1_ind
	order firm_name sic_grouped_code napps pw pw_se pb pb_se log_dif log_dif_se post_mean_beta lci uci grade25 grade1 ind_post_mean_beta ind_lci ind_uci grade25_ind grade1_ind
	sort grade1

	if "`grp'" == "race" {
		outsheet using tables/tableF5.csv, comma replace
	}
	else {
		outsheet using tables/tableF6.csv, comma replace

	}
}