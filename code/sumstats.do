*** Construct summary statistics for firm-level estimates

* Basic setup
clear all
cap set more off
cap set trace off 
cap log close

* Compute sumstats
local r = 1
matrix sumstats = J(2,13,.)
foreach grp in "race" "gender" {
	insheet using data/theta_estimates_`grp'.csv, comma clear
	foreach var of varlist pw pb dif log_dif {
		gen `var'_se2 = `var'_se^2
	}
	distinct firm_id 
	matrix sumstats[`r',1] = r(ndistinct)
	qui su pw 
	matrix sumstats[`r',2] = r(mean)
	qui su pw_se2 
	matrix sumstats[`r',3] = sqrt(r(sum)/r(N)^2)
	qui su pb
	matrix sumstats[`r',4] = r(mean)
	qui su pb_se2 
	matrix sumstats[`r',5] = sqrt(r(sum)/r(N)^2)
	qui su dif
	matrix sumstats[`r',6] = r(mean)
	qui su dif_se2 
	matrix sumstats[`r',7] = sqrt(r(sum)/r(N)^2)
	qui su log_dif
	matrix sumstats[`r',8] = r(mean)
	qui su log_dif_se2 
	matrix sumstats[`r',9] = sqrt(r(sum)/r(N)^2)
	qui su log_dif_se
	matrix sumstats[`r',10] = r(mean)
	total napps
	matrix sumstats[`r',11] = _b[napps]
	total njobs
	matrix sumstats[`r',12] = _b[njobs]

	local ++ r
}

preserve
clear 
svmat sumstats

rename sumstats1 nfirm
rename sumstats11 njobs
rename sumstats12 napps
rename sumstats2 pw
rename sumstats3 pw_se
rename sumstats4 pb
rename sumstats5 pb_se
rename sumstats6 dif
rename sumstats7 dif_se
rename sumstats8 log_dif
rename sumstats9 log_dif_se
rename sumstats10 avg_log_dif_se

outsheet using tables/table2.csv, comma replace
restore

clear
matrix sumstats = J(100,13,.)
insheet using data/theta_estimates_race.csv, comma clear

foreach var of varlist pw pb dif log_dif {
	gen `var'_se2 = `var'_se^2
}
distinct firm_id 
matrix sumstats[`r',1] = r(ndistinct)
qui su pw 
matrix sumstats[`r',2] = r(mean)
qui su pw_se2 
matrix sumstats[`r',3] = sqrt(r(sum)/r(N)^2)
qui su pb
matrix sumstats[`r',4] = r(mean)
qui su pb_se2 
matrix sumstats[`r',5] = sqrt(r(sum)/r(N)^2)
qui su dif
matrix sumstats[`r',6] = r(mean)
qui su dif_se2 
matrix sumstats[`r',7] = sqrt(r(sum)/r(N)^2)
qui su log_dif
matrix sumstats[`r',8] = r(mean)
qui su log_dif_se2 
matrix sumstats[`r',9] = sqrt(r(sum)/r(N)^2)
qui su log_dif_se
matrix sumstats[`r',10] = r(mean)
total napps
matrix sumstats[`r',11] = _b[napps]
total njobs
matrix sumstats[`r',12] = _b[njobs]

levelsof sic_combined, local(sics)
foreach sic of local sics {
	di `sic'
	local ++ r
	distinct firm_id if sic_combined == `sic'
	matrix sumstats[`r',1] = r(ndistinct)
	qui su pw if sic_combined == `sic'
	matrix sumstats[`r',2] = r(mean)
	qui su pw_se2 if sic_combined == `sic'
	matrix sumstats[`r',3] = sqrt(r(sum)/r(N)^2)
	qui su pb if sic_combined == `sic'
	matrix sumstats[`r',4] = r(mean)
	qui su pb_se2 if sic_combined == `sic'
	matrix sumstats[`r',5] = sqrt(r(sum)/r(N)^2)
	qui su dif if sic_combined == `sic'
	matrix sumstats[`r',6] = r(mean)
	qui su dif_se2 if sic_combined == `sic'
	matrix sumstats[`r',7] = sqrt(r(sum)/r(N)^2)
	qui su log_dif if sic_combined == `sic'
	matrix sumstats[`r',8] = r(mean)
	qui su log_dif_se2 if sic_combined == `sic'
	matrix sumstats[`r',9] = sqrt(r(sum)/r(N)^2)
	qui su log_dif_se if sic_combined == `sic'
	matrix sumstats[`r',10] = r(mean)
	total napps if sic_combined == `sic'
	matrix sumstats[`r',11] = _b[napps]
	total njobs if sic_combined == `sic'
	matrix sumstats[`r',12] = _b[njobs]
	matrix sumstats[`r',13] = `sic'
}

preserve
clear 
svmat sumstats

rename sumstats1 nfirm
rename sumstats11 napps
rename sumstats12 njobs
rename sumstats13 sic_combined
keep if sic_combined != . 
keep nfirm njobs napps sic_combined

tempfile sic_sums
save `sic_sums', replace

insheet using dump/formatted_sic_names.csv, comma clear names
merge 1:1 sic_combined using `sic_sums', nogen keep(3)

outsheet using tables/tableF3.csv, comma replace
restore

