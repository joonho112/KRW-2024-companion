clear
cap set more off
cap  set trace  off

foreach char in "race" "gender" {
 *********ONE-LEVEL MODEL
 
	********* PLOT THETA DISTRIBUTION

		*Import data
		import delimited "data/theta_estimates_matlab_`char'.csv", clear
		
		ren v1 d
		ren v2 y
		ren v3 s
		gen hist=1
		tempfile ys
		save "`ys'"
		
		*Get data set with distribution
		import delimited "dump/g_xi_groupfx0_`char'.csv", clear
		ren v1 x
		ren v2 g
		ren v3 mu
		ren v4 beta
		gen dist=1
		append using "`ys'"
		
		*Standardize
		sum mu
		local mu=r(mean)
		sum beta
		local beta=r(mean)
		gen v=(y-(`mu'))/(s^(`beta'))
		if "`char'"=="race" {
			replace v=y/(s^(`beta'))
		}
		
		*Make plot
		if "`char'"=="race" {
			graph twoway hist v if hist==1, width(0.1) color(navy) fintensity(0) ///
				|| line g x if dist==1, lcolor(maroon) ///
				xtitle("Standardized contact penalty") ytitle("Density") graphregion(color(white)) ///
				legend(off)
		graph export "figures/figure4ai.pdf", replace			
		}
		if "`char'"=="gender" {
			graph twoway hist v if hist==1, width(0.4) color(navy) fintensity(0) ///
				|| line g x if dist==1, lcolor(maroon) ///
				xtitle("Standardized contact penalty") ytitle("Density") graphregion(color(white)) ///
				legend(off)	
		graph export "figures/figure11ai.pdf", replace			
		}

		*Import data
		import delimited "data/theta_estimates_matlab_`char'.csv", clear
		ren v1 d
		ren v2 y
		ren v3 s

		qui su y, d
		local ymean : di %4.3f `=r(mean)'
		local dvar = r(Var)

		gen tmp = s^2
		qui su tmp
		local meanse = r(mean)
		local sd_est = (`dvar' - `meanse')^(0.5)
		local bc_sd : di %4.3f `sd_est'

		gen hist=1
		tempfile ys
		save "`ys'"
		
		*Get data set with distribution
		import delimited "dump/g_theta_groupfx0_`char'.csv", clear
		ren v1 x
		ren v2 g
		replace g = 0 if g < 0
		su x [aw=g], d
		local decon_mean : di %4.3f `=r(mean)'
		local decon_sd : di %4.3f `=r(sd)'
		gen dist=1
		append using "`ys'"
		save "`ys'", replace

		* Get NPMLE
		insheet using "dump/marg_theta_npmle_`char'.csv", clear comma
		rename v1 y
		gen m1 = _n
		tempfile npmle
		save `npmle', replace

		insheet using "dump/supp_theta_npmle_`char'.csv", clear comma
		rename v1 x
		gen m1 = _n
		merge 1:1 m1 using `npmle', nogen keep(3)
		gen dtype = "npmle"
		drop m1

		* Rescale
		gen tmp = x - x[_n-1]
		qui su tmp
		replace y = y / r(max) / 6
		drop tmp

		replace y = 0 if y < 0
		su x [aw=y], d
		local npmle_mean : di %4.3f `=r(mean)'
		local npmle_sd : di %4.3f `=r(sd)'

		save `npmle', replace
		append using "`ys'"

		qui su g
		local ymax = r(max)
		
		*Make plot
		if "`char'"=="race" {
			graph twoway hist y if hist==1, width(0.05) color(navy) fintensity(0) ///
				|| line g x if dist==1, lcolor(maroon) ///
				|| bar y x if dtype == "npmle", color(dkgreen%90) barwidth(.0002) ///
				xtitle("Contact penalty") ytitle("Density") graphregion(color(white)) ///
				legend(off) ///
				xlabel(-0.6(0.2)1) ///
				text(`ymax' 1 "Bias-corrected SD: `bc_sd'" "Decon. implied SD: `decon_sd'" "NPMLE implied SD: `npmle_sd'" "Mean: `ymean'" "Decon. implied mean: `decon_mean'" "NPMLE implied mean: `npmle_mean'", size(small) just(right) placement(swest))
			graph export "figures/figure4aii.pdf", replace
		}
		if "`char'"=="gender" {
			graph twoway hist y if hist==1, width(0.1) color(navy) fintensity(0) ///
				|| line g x if dist==1  & abs(x)<2, lcolor(maroon) ///
				|| bar y x if dtype == "npmle", color(dkgreen%90) barwidth(.0002) ///
				xtitle("Contact penalty") ytitle("Density") graphregion(color(white)) ///
				legend(off) ///
				xlabel(-2(0.5)2) ///
				text(`ymax' 2 "Bias-corrected SD: `bc_sd'" "Decon. implied SD: `decon_sd'" "NPMLE implied SD: `npmle_sd'" "Mean: `ymean'" "Decon. implied mean: `decon_mean'" "NPMLE implied mean: `npmle_mean'", size(small) just(right) placement(swest))
			graph export "figures/figure11aii.pdf", replace
		}

 
 **********MULTILEVEL MODEL
 
 	********* PLOT STANDARDIZED DISTRIBUTION
		*Import data set with within distribution
		import delimited "dump/g_xi_groupfx1_`char'.csv", clear
		ren v1 x
		ren v2 g
		ren v3 mu
		ren v4 beta
		gen dist_xi=1
		sum mu
		local mu=r(mean)
		sum beta
		local beta=r(mean)
		tempfile ys
		save "`ys'"
		
		*Import data
		import delimited "data/theta_estimates_matlab_`char'.csv", clear
		ren v1 d
		ren v2 y
		ren v3 s
		gen hist=1
		
		*Compute within and between estimates
		gen v=(y-(`mu'))/(s^(`beta'))
		if "`char'"=="race" {
			replace v=y/(s^(`beta'))
		}
		bys d: egen eta=mean(v)
		if "`char'"=="race" {
			replace eta=eta/`mu'
		}
		gen xi=v - eta
		if "`char'"=="race" {
			replace xi=v/eta
		}
		
		*Add within distribution
		append using "`ys'"
		

		*Add between distribution
		tempfile file1
		save "`file1'"
		import delimited "dump/g_psi_`char'.csv", clear
		ren v1 x
		ren v2 g
		drop v3
		gen dist_psi=1
		append using "`file1'"

		di "`char'"
		di "between"
		su eta
		di "within"
		su xi

		*Make plot
		if "`char'"=="race" {
			graph twoway hist xi if hist==1 & inrange(xi,-2,4), width(0.1) color(maroon%60) fintensity(0) ///
				|| hist eta if hist==1 & abs(eta) <= 5, width(0.1) color(navy%60) fintensity(0) ///
				|| line g x if dist_xi==1, lcolor(maroon%60) ///
				|| line g x if dist_psi==1, lcolor(navy%60) ///
				xtitle("Standardized contact penalty") ytitle("Density") graphregion(color(white)) ///
				legend(lab(1 "Within") lab(2 "Between") order(1 2) position(2) ring(0) region(color(white)))
			graph export "figures/figure4bi.pdf", replace
		}
		if "`char'"=="gender" {
			graph twoway hist xi if hist==1 & abs(xi) <= 5, width(0.4) color(maroon%60) fintensity(0) ///
				|| hist eta if hist==1 & abs(eta) <= 5, width(0.4) color(navy%60) fintensity(0) ///
				|| line g x if dist_xi==1, lcolor(maroon%60) ///
				|| line g x if dist_psi==1, lcolor(navy%60) ///
				xtitle("Standardized contact penalty") ytitle("Density") graphregion(color(white)) ///
				legend(lab(1 "Within") lab(2 "Between") order(1 2) position(2) ring(0) region(color(white)))
			graph export "figures/figure11bi.pdf", replace
		}
		
	
	********* PLOT THETA DISTRIBUTION
	
		*Import data
		import delimited "data/theta_estimates_matlab_`char'.csv", clear
		ren v1 d
		ren v2 y
		ren v3 s
		gen hist=1
		tempfile ys
		save "`ys'"
		
		*Get data set with distribution
		import delimited "dump/g_theta_groupfx1_`char'.csv", clear
		ren v1 x
		ren v2 g
		replace g = 0 if g < 0
		su x [aw=g], d
		local decon_mean : di %4.3f `=r(mean)'
		local decon_sd : di %4.3f `=r(sd)'

		gen dist=1
		append using "`ys'"

		qui su g
		local ymax = r(max)

		*Make plot
		if "`char'"=="race" {
			drop if dist==1 & x>1
			graph twoway hist y if hist==1, width(0.05) color(navy) fintensity(0) ///
				|| line g x if dist==1, lcolor(maroon) ///
				xtitle("Contact penalty") ytitle("Density") graphregion(color(white)) ///
				xlabel(-0.6(0.2)1) legend(off) ///
				text(`ymax' 1 "Bias-corrected SD: `bc_sd'" "Decon. implied SD: `decon_sd'" "Mean: `ymean'" "Decon. implied mean: `decon_mean'", size(small) just(right) placement(swest))
			graph export "figures/figure4bii.pdf", replace
		}
		if "`char'"=="gender" {
			graph twoway hist y if hist==1, width(0.1) color(navy) fintensity(0) ///
				|| line g x if dist==1 & abs(x)<2, lcolor(maroon) ///
				xtitle("Contact penalty") ytitle("Density") graphregion(color(white)) ///
				xlabel(-2(0.5)2) legend(off) ///
				text(`ymax' 2 "Bias-corrected SD: `bc_sd'" "Decon. implied SD: `decon_sd'" "Mean: `ymean'" "Decon. implied mean: `decon_mean'", size(small) just(right) placement(swest))
			graph export "figures/figure11bii.pdf", replace
		}

}
