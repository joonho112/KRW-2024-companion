*** Construct estimates of name-specific contact gaps

* Basic setup
clear all
cap set more off
cap set trace off 
cap log close
set matsize 11000
set seed 17283

* Custom packages
ssc install distinct

* Load raw data
use "data/data.dta", clear

* Code main callback outcome
gen Y = cb

* Recode name id, code name dummies
egen f = group(firstname)
sum f, detail
local F=r(max)

* Re-weighted to make wave distribution balanced
gen wave_weight = .
foreach w of numlist 1/5 {
	bys f: egen mean`w' = mean(wave == `w')
	replace wave_weight = 1/mean`w' if wave == `w'
}

* Make summary stats table
matrix sumstats = J(4,6,.)
local r = 1
foreach sex in "Male" "Female" {
	foreach race in "Black" "White" {
		qui reg Y if gender == "`sex'" & race == "`race'" [w=wave_weight], robust
		matrix sumstats[`r',1] = _b[_cons]
		matrix sumstats[`r',2] = _se[_cons]
		matrix sumstats[`r',3] = e(N)
		distinct firstname if gender == "`sex'" & race == "`race'"
		matrix sumstats[`r',4] = r(ndistinct)

		* Wald test
		qui reg Y i.f if gender == "`sex'" & race == "`race'" [w=wave_weight], robust
		testparm i.f
		matrix sumstats[`r',5] = r(F)*r(df)
		matrix sumstats[`r',6] = chi2tail(r(df),r(F)*r(df))
		local ++ r
	}
}

preserve 
clear
svmat sumstats
local r = 1
gen sex = ""
gen race = ""
foreach sex in "Male" "Female" {
	foreach race in "Black" "White" {
		replace sex = "`sex'" if _n == `r'
		replace race = "`race'" if _n == `r'
		local ++ r
	}
}
rename sumstats1 contact_rate
rename sumstats2 contact_rate_se
rename sumstats3 n_apps
rename sumstats4 n_first_names
rename sumstats5 chi2_stat
rename sumstats6 chi2_pval

outsheet using tables/table1.csv, comma replace
restore

* Collect results
matrix results = J(`F',3,.)
matrix colnames results = "name_id" "napps" "njobs"
foreach f of numlist 1/`F' {
	qui su f if f == `f'
	matrix results[`f',1] = r(max)
	qui distinct app_id if f == `f'
	matrix results[`f',2] = r(ndistinct)
	qui distinct job_id if f == `f'
	matrix results[`f',3] = r(ndistinct)
}
	
local estimators "reg"
local weights "jw"
* Loop over simple estimators
foreach estimator of local estimators {
	di "Working on `estimator' estimates"
	* Loop over weights
	foreach weight of local weights {
		* Collect results
		matrix tmpr = J(`F',4,.)
		matrix colnames tmpr = "p" "p_se" "vst" "vst_se"

		* Fit model and record results
		foreach f of numlist 1/`F' {
			di "Working on firm `f'"
			qui reg Y if f == `f' [w=wave_weight], robust
			matrix tmpr[`f',1] = _b[_cons]
			matrix tmpr[`f',2] = _se[_cons]

			qui nlcom asin(_b[_cons]^0.5)
			mat tmp = r(b)
			matrix tmpr[`f',3] = tmp[1,1]
			mat tmp = r(V)
			matrix tmpr[`f',4] = tmp[1,1]^0.5
		}

		* Combine
		matrix results = results , tmpr
	}
}

* Save nsame
keep firstname race gender f
rename f name_id
duplicates drop
tempfile names 
save `names', replace

* Save
clear
svmat results, names(col)
merge 1:1 name_id using `names', nogen 

sort firstname
egen fname_id = group(firstname)
outsheet using data/theta_names_estimates.csv, comma replace


*** Add unbiased variance estimates to Table 1
insheet using data/theta_names_estimates.csv, comma clear
gen tmp = p_se^2
qui su p, d
local var_est = r(Var)
qui su tmp, d
local name_sd = ((_N-1)/_N *(`var_est' - r(mean)))^0.5
di "Est contact rate SD across names `name_sd'""

insheet using tables/table1.csv, comma clear
gen tmp = contact_rate_se^2
qui su contact_rate, d
local var_est = r(Var)
qui su tmp, d
local between_sd = ((_N-1)/_N *(`var_est' - r(mean)))^0.5
di "Est between group name contact rate SD `between_sd'"
local r2 = `between_sd'^2/(`name_sd'^2)
set obs 5
gen total_sd = `name_sd' if _n == 5
gen between_sd = `between_sd' if _n == 5
gen r2 = `r2' if _n == 5
drop tmp
outsheet using tables/table1.csv, comma replace


