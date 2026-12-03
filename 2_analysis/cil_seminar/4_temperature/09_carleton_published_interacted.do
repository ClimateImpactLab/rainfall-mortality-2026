/*
09_carleton_published_interacted.do

The published Carleton et al. (2022) interacted age-specific response (the
main model, Agespec_interaction_response.ster, as in their Figure I): the 36
temperature coefficients (age group x polynomial order x {main, x log GDP
per capita, x long-run temperature}) and their vcov, so 10 can evaluate the
response at any income and climate.

Their covariates: loggdppc_adm1_avg and lr_tavg_GMFD_adm1_avg (GMFD, ours is
ERA5-Land). Polynomial terms are sums over the year's days of T^k, so one day
at T vs 20 C is sum_k (b_k + g_k * inc + h_k * clim) * (T^k - 20^k).

Input:  /project/cil/battuta_shares/gcp/estimation/mortality/release_2020/
        data/1_estimation/1_ster/age_spec_interacted/Agespec_interaction_response.ster
Output: output/data/temperature_response/interacted/carleton_published_interacted.csv
        (one row per coefficient: name, b, then v1-v36 the vcov row)

Run from this folder (login node is fine):
  module load stata/18
  stata-mp -b do 09_carleton_published_interacted.do
*/

clear all
set more off

local ster "/project/cil/battuta_shares/gcp/estimation/mortality/release_2020/data/1_estimation/1_ster/age_spec_interacted/Agespec_interaction_response.ster"
local out "../../../output/data/temperature_response/interacted"
cap mkdir "../../../output/data/temperature_response"
cap mkdir "`out'"

estimates use "`ster'"

* The temperature terms are the first 36 coefficients
mata:
nm = st_matrixcolstripe("e(b)")[1..36, 2]
assert(all(strpos(nm, "tavg_poly_") :> 0))
b = st_matrix("e(b)")[1, 1..36]'
V = st_matrix("e(V)")[1..36, 1..36]
end

clear
set obs 36
gen str80 name = ""
gen double b = .
forvalues j = 1/36 {
	gen double v`j' = .
}
mata: st_sstore(., "name", nm); st_store(., "b", b); st_store(., 3..38, V)

export delimited using "`out'/carleton_published_interacted.csv", replace
