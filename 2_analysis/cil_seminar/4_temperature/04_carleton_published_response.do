/*
04_carleton_published_response.do

The published Carleton et al. (2022) age-specific temperature response
(Figure D3, preferred spec2), as curves to overlay on ours (05).

Spec2: deaths per 100,000 (winsorized at the 99th pct) on a 4th-order GMFD
temperature polynomial by age group, FE adm2 x age (x CHN_ts) and
country x year x age, population weighted, SEs clustered by ADM1.
See carleton_mortality_2022/1_estimation/3_regressions/2_age_spec/.

Response: one day at T vs one day at 20 C, sum_k b_k (T^k - 20^k), T from
-15 to 45 C, with the delta-method SE, as in Figure_D3_age_spec_plots.do.

Input:  /project/cil/battuta_shares/gcp/estimation/mortality/release_2020/
        data/1_estimation/1_ster/age_spec/Agespec_response_spec2.ster
Output: output/data/temperature_response/carleton_published_spec2.csv

Run from this folder (login node is fine, it only loads the ster):
  module load stata/18
  stata-mp -b do 04_carleton_published_response.do
*/

clear all
set more off

local ster "/project/cil/battuta_shares/gcp/estimation/mortality/release_2020/data/1_estimation/1_ster/age_spec/Agespec_response_spec2.ster"
local out "../../../output/data/temperature_response"
cap mkdir "../../../output/data"
cap mkdir "`out'"

* Temperature grid, relative to a 20 C day
local tmin = -15
local tmax = 45
local tref = 20

estimates use "`ster'"
local N = e(N)
matrix B = e(b)
matrix V = e(V)

* The response and its SE for one age group, from B and V:
* w_k = T^k - 20^k, est = w'b, se = sqrt(w'Vw)
mata:
void carleton_curve(string scalar names, real scalar a, real scalar tref) {
	string rowvector nm, cn
	real rowvector idx
	real matrix b, V, W
	real colvector r, t
	real scalar k, j
	nm = tokens(names)
	b = st_matrix("B"); V = st_matrix("V")
	// age 1 is stored as 1b.agegroup#...
	cn = subinstr(st_matrixcolstripe("B")[., 2]', "b.agegroup", ".agegroup")
	idx = J(1, 4, .)
	for (k = 1; k <= 4; k++) {
		for (j = 1; j <= cols(cn); j++) if (cn[j] == nm[k]) idx[k] = j
	}
	if (missing(idx)) _error("coefficient not found: " + names)
	r = selectindex(st_data(., "agegroup") :== a)
	t = st_data(r, "temp")
	W = J(rows(t), 4, .)
	for (k = 1; k <= 4; k++) W[., k] = t:^k :- tref^k
	st_store(r, "est", W * b[idx]')
	st_store(r, "se", sqrt(rowsum((W * V[idx, idx]) :* W)))
}
end

* One row per temperature and age group (1 = 0-4, 2 = 5-64, 3 = 65+)
clear
set obs `=3 * (`tmax' - `tmin' + 1)'
gen agegroup = ceil(_n / (`tmax' - `tmin' + 1))
bysort agegroup: gen temp = _n + `tmin' - 1
gen est = .
gen se = .
forvalues a = 1/3 {
	local names ""
	forvalues k = 1/4 {
		local names "`names' `a'.agegroup#c.tavg_poly_`k'_GMFD"
	}
	mata: carleton_curve("`names'", `a', `tref')
}

gen model = "ols"
gen sample = "carleton_published"
gen fe = "carleton"
gen n = `N'
sort agegroup temp
order agegroup temp est se model sample fe n
export delimited using "`out'/carleton_published_spec2.csv", replace
