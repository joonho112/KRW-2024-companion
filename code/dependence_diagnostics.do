*** Dependence diagnostics for race and gender

* Basic setup
clear all
cap set more off
cap set trace off 
cap log close
set matsize 11000
set seed 891239

* Race
insheet using dump/ranking_results_log_dif_binary_race.csv, comma clear

local beta = 0.510
local mu = 0.308
local sigv = 0.207
gen hatt = (est - `mu'*se^`beta') / (est^(2*`beta')*`sigv'^2 + se^2)^0.5

twoway (scatter est se, mc(navy%90)) (scatter post_mean_beta se, symb(Sh) mc(maroon%80)) (function y = x^`beta'*`mu', range(0 0.5) lc(dkgreen%60) lw(thick)), graphregion(color(white)) xtitle("s{subscript:i}") ytitle("") legend(order(1 "Point estimate" 2 "Posterior mean") ring(0) position(7) region(color(none)))
graph export figures/figureF3a.pdf, replace 

twoway (scatter hatt se) (function y = 0, range(0 0.5) lc(dkgreen%60) lw(thick)), graphregion(color(white)) xtitle("s{subscript:i}") ytitle("`=ustrunescape("T\u0302")'{subscript:i}") legend(off)
graph export figures/figureF3b.pdf, replace 


* Gender
insheet using dump/ranking_results_log_dif_binary_gender.csv, comma clear

local beta = 1.255
local mu = -0.009
local sigv = 1.234
gen hatt = (est - `mu') / (se^(2*`beta')*`sigv'^2 + se^2)^0.5

twoway (scatter est se, mc(navy%90)) (scatter post_mean_beta se, symb(Sh) mc(maroon%80)) (function y = `mu', range(0 0.8) lc(dkgreen%60) lw(thick)), graphregion(color(white)) xtitle("s{subscript:i}") ytitle("") legend(order(1 "Point estimate" 2 "Posterior mean") ring(0) position(7) region(color(none)))
graph export figures/figureF4a.pdf, replace 

twoway (scatter hatt se) (function y = 0, range(0 0.8) lc(dkgreen%60) lw(thick)), graphregion(color(white)) xtitle("s{subscript:i}") ytitle("`=ustrunescape("T\u0302")'{subscript:i}") legend(off)
graph export figures/figureF4b.pdf, replace 