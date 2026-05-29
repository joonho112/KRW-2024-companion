clear
cap set more off
cap  set trace  off

* Load the NPMLE density
insheet using "dump/npmle_names.csv", clear comma
rename v1 y
gen m1 = _n
tempfile npmle
save `npmle', replace

insheet using "dump/npmle_supp_names.csv", clear comma
rename v1 x
gen m1 = _n
merge 1:1 m1 using `npmle', nogen keep(3)

su x [aw=y], d
local npmle_mean_vst : di %5.4f `=r(mean)'
local npmle_sd_vst : di %5.4f `=r(sd)'

gen tmp = sin(x)^2 if x != .
su tmp [aw=y], d
local npmle_mean : di %5.4f `=r(mean)'
local npmle_sd : di %5.4f `=r(sd)'
drop tmp

gen dtype = "npmle"
drop m1
save `npmle', replace

* Load the Efron results
insheet using "dump/names_decon.csv", comma clear
qui su y
replace y = y/r(max)/3
su x [aw=y], d
local decon_mean_vst : di %5.4f `=r(mean)'
local decon_sd_vst : di %5.4f `=r(sd)'

gen tmp = sin(x)^2 if x != .
su tmp [aw=y], d
local decon_mean : di %5.4f `=r(mean)'
local decon_sd : di %5.4f `=r(sd)'
drop tmp

gen dtype = "efron"
append using `npmle'
save `npmle', replace

* Load the data 
insheet using data/theta_names_estimates.csv, comma clear

* Save means as locals
foreach r in "Black" "White" {
	foreach g in "Female" "Male" {
		qui su vst if race == "`r'" & gender == "`g'"
		local vst_`r'_`g' = r(mean)
		qui su p if race == "`r'" & gender == "`g'"
		local p_`r'_`g' = r(mean)
	}
}
su vst
local mean_vst : di %5.4f `=r(mean)'
gen tmp = vst_se^2
qui su vst, d
local var_est = r(Var)
qui su tmp, d
local _tmp = ((_N-1)/_N *(`var_est' - r(mean)))^0.5
local sd_vst : di %5.4f `_tmp'
drop tmp 

su p
local mean_p : di %5.4f `=r(mean)'
gen tmp = p_se^2
qui su p, d
local var_est = r(Var)
qui su tmp, d
local _tmp = ((_N-1)/_N *(`var_est' - r(mean)))^0.5
local sd_p : di %5.4f `_tmp'
drop tmp 

keep vst p
gen dtype = "data"
append using `npmle'
save `npmle', replace

* Make the first graph
twoway (hist vst if dtype == "data", width(0.0025) color(navy) fintensity(0) frac)  ///
	(line y x if dtype == "efron", lcolor(maroon)) ///
	(bar y x if dtype == "npmle", color(dkgreen%90) barwidth(.0002)), ///
	graphregion(color(white)) legend(off) yscale(range(0 0.5)) ylabel(0(0.1)0.5) ///
	xtitle("Transformed contact rate") ytitle("Scaled density / mass") ///
	xline(`vst_Black_Male', lp(dash) lc(navy%40)) text(0.5 `vst_Black_Male' "Black" "Male", orient(vertical) size(small)) ///
	xline(`vst_Black_Female', lp(dash) lc(navy%40)) text(0.5 `vst_Black_Female' "Black" "Female", orient(vertical) size(small))  /// 
	xline(`vst_White_Male', lp(dash) lc(navy%40)) text(0.5 `vst_White_Male' "White" "Male", orient(vertical) size(small)) ///
	xline(`vst_White_Female', lp(dash) lc(navy%40))  text(0.5 `vst_White_Female' "White" "Female", orient(vertical) size(small))  ///
	text(.5 0.56 "Bias-corrected SD: `sd_vst'" "Decon. implied SD: `decon_sd_vst'" "NPMLE implied SD: `npmle_sd_vst'"  "Mean: `mean_vst'" "Decon. implied mean: `decon_mean_vst'" "NPMLE implied mean `npmle_mean_vst'", size(small) placement(swest) justification(right))
graph export figures/figure1a.pdf, replace

replace x = sin(x)^2 if x != .
twoway (hist p if dtype == "data", width(0.0025) color(navy) fintensity(0) frac)  ///
	(line y x if dtype == "efron", lcolor(maroon)) ///
	(bar y x if dtype == "npmle", color(dkgreen%90) barwidth(.0002)), ///
	graphregion(color(white)) legend(off) yscale(range(0 0.5)) ylabel(0(0.1)0.5) ///
	xtitle("Contact rate") ytitle("Scaled density / mass") ///
	xline(`p_Black_Male', lp(dash) lc(navy%40)) text(0.5 `p_Black_Male' "Black" "Male", orient(vertical) size(small)) ///
	xline(`p_Black_Female', lp(dash) lc(navy%40)) text(0.5 `p_Black_Female' "Black" "Female", orient(vertical) size(small))  /// 
	xline(`p_White_Male', lp(dash) lc(navy%40)) text(0.5 `p_White_Male' "White" "Male", orient(vertical) size(small)) ///
	xline(`p_White_Female', lp(dash) lc(navy%40))  text(0.5 `p_White_Female' "White" "Female", orient(vertical) size(small))  ///
	text(.5 0.28 "Bias-corrected SD: `sd_p'" "Decon. implied SD: `decon_sd'" "NPMLE implied SD: `npmle_sd'"  "Mean: `mean_p'" "Decon. implied mean: `decon_mean'" "NPMLE implied mean `npmle_mean'", size(small) placement(swest) justification(right))
graph export figures/figure1b.pdf, replace