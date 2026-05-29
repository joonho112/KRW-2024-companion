*** Insheet names
insheet using dump/ranking_names.csv, comma clear
rename obs_idx name_id
tempfile ranks
save `ranks', replace

local grad_name "grades_lamb025"

*** Insheet estimates
insheet using data/theta_names_estimates.csv, comma clear
merge 1:1 name_id using `ranks', nogen keep(3)

** Condorcet ranks
gen crank = grades_lamb1
tab race if crank <= 37
tab race if crank > 37
tab gender if crank <= 37
tab gender if crank > 37

** Grade states
gen grade = `grad_name'
replace grade = grade-1
tab race if grade == 0
tab race if grade == 1
tab gender if grade == 0
tab gender if grade == 1

gen s=p_se
gen b=p

gen grade_letter="*"
replace grade_letter="**" if grade==0

graph twoway scatter b s if grade_letter=="*", mcolor(navy%50) msymbol(circle) ///
	|| scatter b s if grade_letter=="**", mcolor(forest_green%50) msymbol(square) ///
	scheme(s1color) xtitle("Standard error") ytitle("Contact rate") ///
	legend(lab(1 "*") lab(2 "**") region(color(white)) rows(1))
graph export figures/figureF1.pdf, replace


* Pseudo r2
gen male = gender == "Male"
gen white = race == "White"
matrix results = J(100,8,.)
local r = 1
foreach var of varlist grades_lamb* {
	di "`var'"

	capture {
	qui logit male i.`var'
	matrix results[`r',1] = e(r2_p)
	lroc, nograph
	matrix results[`r',2] = r(area)

	qui logit white i.`var'
	matrix results[`r',3] = e(r2_p)
	lroc, nograph
	matrix results[`r',4] = r(area)

	qui distinct `var'
	matrix results[`r',5] = r(ndistinct)

	di regexm("`var'", "lamb([0-9]+)")  
	local lambda = regexs(1)
   	matrix results[`r',6] = `lambda'

	local ++ r
	}

}


clear
svmat results
gen lambda = (_n-1)/100
keep if lambda <= 0.6
keep if results5 > 1
tostring results5, gen(symbol)

list results1 results3 lambda symbol if symbol == "5"
list results1 results3 lambda symbol if symbol == "4"

twoway (scatter results1 lambda, mlab(symbol) mlabpos(0) msym(Oh) msize(large) color(maroon%30) mlabcolor(maroon)) (scatter results3 lambda, mlab(symbol) mlabpos(0) msym(none) msym(Oh) msize(large) color(navy%30) mlabcolor(navy)), graphregion(color(white)) xtitle({&lambda}) ytitle("Pseudo R{superscript:2}") legend(order(1 "Sex" 2 "Race") region(color(white)))
graph export figures/figureF2a.pdf, replace 

twoway (scatter results2 lambda, mlab(symbol) mlabpos(0) msym(Oh) msize(large) color(maroon%30) mlabcolor(maroon)) (scatter results4 lambda, mlab(symbol) mlabpos(0) msym(none) msym(Oh) msize(large) color(navy%30) mlabcolor(navy)), graphregion(color(white)) xtitle({&lambda}) ytitle("AUC") legend(order(1 "Sex" 2 "Race") region(color(white)))
graph export figures/figureF2b.pdf, replace 


