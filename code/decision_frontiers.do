clear
cap set more off
cap log close
cap set trace off

foreach grp in "race" "gender" {
	local model "log_dif_binary"
	insheet using dump/ranking_results_`model'_`grp'.csv, comma clear

	gen s=se
	gen b=est
	gen grade = grades_lamb025

	gen grade_letter="*"
	replace grade_letter="**" if grade==2
	replace grade_letter="***" if grade==3
	replace grade_letter="****" if grade==4

	di "`grp'"
	bys grade: su post_mean_beta
	gen abs_post_mean = abs(post_mean_beta)
	tab grades_lamb1 if abs_post_mean >= .2

	if "`grp'" == "race" {
		graph twoway scatter b s if grade_letter=="*", mcolor(navy%50) msymbol(circle) ///
			|| scatter b s if grade_letter=="**", mcolor(forest_green%50) msymbol(square) ///
			|| scatter b s if grade_letter=="***", mcolor(sandb%50) msymbol(diamond) ///
			scheme(s1color) xtitle("Standard error") ytitle("Contact penalty") ///
			legend(lab(1 "*") lab(2 "**") lab(3 "***") region(color(white)) rows(1))
	}
	else {
		graph twoway scatter b s if grade_letter=="*", mcolor(navy%50) msymbol(circle) ///
			|| scatter b s if grade_letter=="**", mcolor(forest_green%50) msymbol(square) ///
			|| scatter b s if grade_letter=="***", mcolor(sandb%50) msymbol(diamond) ///
			|| scatter b s if grade_letter=="****", mcolor(maroon%50) msymbol(triangle) ///
			scheme(s1color) xtitle("Standard error") ytitle("Contact penalty") ///
			legend(lab(1 "*") lab(2 "**") lab(3 "***") lab(4 "****") region(color(white)) rows(1))
	}
	if "`grp'" == "race" {
		graph export figures/figureF5.pdf, replace
	}
	else {
		graph export figures/figureF6.pdf, replace
	}
}
