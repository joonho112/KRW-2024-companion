*** Construct estimates for use in report cards

* Basic setup
clear all
cap set more off
cap set trace off 
cap log close
set matsize 11000
set seed 891239

* Loop over gender and race
foreach cat in "race" "gender" {
	* Updated SIC groupings
	insheet using dump/sic_updates.csv, comma clear
	tempfile sic_updates
	save `sic_updates', replace

	* Load raw data
	use "data/data.dta", clear

	* Code treatment
	if "`cat'" == "race" {
		gen D=(race=="Black")
	}
	else {
		gen D=(gender=="Female")	
	}

	* Code main callback outcome
	gen Y = cb

	* Keep firms with high enough contact rates
	bys firm_id: egen ybar = mean(Y)
	keep if ybar>0.03

	* Keep with at least 40 jobs
	bys firm_id: egen njobs = nvals(job_id)
	keep if njobs >= 40

	* Update SIC
	merge m:1 firm_id using `sic_updates', nogen assert(3)
	gen sic_qje = sic_combined
	replace sic_combined = new_sic_numeric

	* Waves
	bys firm_id: egen nwave = nvals(wave)

	* Applications per job
	bys job_id: egen jw = count(app_id)
	replace jw = 8/jw

	* Estimators and weights to use
	local estimators "reg"
	local weights "jw"

	* Recode firm id, code firm dummies and interactions
	egen f = group(firm_id)
	sum f, detail
	local F=r(max)

	* Add contractor status
	preserve
	insheet using dump/federal_contractors.csv, comma clear names
	destring firm_id, force replace
	drop if firm_id == .
	tempfile feds
	save `feds', replace
	restore
	merge m:1 firm_id using `feds', keep(3 1) nogen
	gen fed_contractor = contractor != "No"

	* Collect results
	matrix results = J(`F',14,.)
	matrix colnames results = "firm_id" "njobs" "contractor" "sic_combined" "pw" "pw_se" "pb" "pb_se" "dif" "dif_se"  "pbar" "nwaves" "napps" "sic_qje"
	foreach f of numlist 1/`F' {
		qui su firm_id if f == `f'
		matrix results[`f',1] = r(max)
		qui distinct job_id if f == `f'
		matrix results[`f',2] = r(ndistinct)
		qui su fed_contractor if f == `f'
		matrix results[`f',3] = r(mean)
		qui su sic_combined if f == `f'
		matrix results[`f',4] = r(mean)
		qui reg Y [w=jw] if f == `f' & D == 0, cluster(job_id)
		matrix results[`f',5] = _b[_cons]
		matrix results[`f',6] = _se[_cons]
		qui reg Y [w=jw] if f == `f' & D == 1, cluster(job_id)
		matrix results[`f',7] = _b[_cons]
		matrix results[`f',8] = _se[_cons]
		qui reg Y D [w=jw] if f == `f', cluster(job_id)
		matrix results[`f',9] = -_b[D]
		matrix results[`f',10] = _se[D]
		qui su Y [w=jw] if f == `f'
		matrix results[`f',11] = r(mean)
		qui su nwave if f == `f'
		matrix results[`f',12] = r(mean)
		qui distinct app_id if f == `f'
		matrix results[`f',13] = r(ndistinct)
		qui su sic_qje if f == `f'
		matrix results[`f',14] = r(mean)
	}
		
	local estimators "reg"
	local weights "jw"

	* Loop over simple estimators
	foreach estimator of local estimators {
		di "Working on `estimator' estimates"

		* Loop over weights
		foreach weight of local weights {
			* Collect results
			matrix tmpr = J(`F',2,.)
			matrix colnames tmpr = "log_dif" "log_dif_se"

			* Fit model and record results
			foreach f of numlist 1/`F' {
				di "Working on firm `f'"

				* Compute log difference
				qui `estimator' Y D [aw=`weight'] if f == `f', vce(cluster job_id)
				qui nlcom log(_b[_cons]) - log(_b[D] + _b[_cons])
				mat tmp = r(b)
				matrix tmpr[`f',1] = tmp[1,1]
				mat tmp = r(V)
				matrix tmpr[`f',2] = tmp[1,1]^0.5

			}

			* Combine
			matrix results = results , tmpr
		}
	}

	clear
	svmat results, names(col)

	sort firm_id
	outsheet using data/theta_estimates_`cat'.csv, comma replace

	* Add SIC grouping code for labeling in graphs
	insheet using dump/sic_updates.csv, comma clear
	keep firm_id new_sic
	rename new_sic sic_grouped_code
	tempfile sic_updates
	save `sic_updates', replace

	insheet using data/theta_estimates_`cat'.csv, comma clear
	merge 1:1 firm_id using `sic_updates', nogen
	outsheet using data/theta_estimates_`cat'.csv, comma replace

	* Outsheet version for use in matlab code
	ren log_dif theta_hat
	ren log_dif_se s
	preserve
	egen d=group(sic_combined)
	keep d theta_hat s
	order d theta_hat s
	outsheet using data/theta_estimates_matlab_`cat'.csv, nonames comma replace

	restore
	egen d=group(sic_qje)
	keep d theta_hat s
	order d theta_hat s

	* Export data
	outsheet using data/theta_estimates_matlab_`cat'_orig_sic.csv, nonames comma replace
}

