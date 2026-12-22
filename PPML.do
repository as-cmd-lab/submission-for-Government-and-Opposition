********************************************************************************
* [Setup] Load data and construct per-million / per-thousand COVID-19 variables
* (if not already generated)
* //** 12/10 Finalized model — do not modify
********************************************************************************
use "G:\My Drive\working paper\electoral cycle and chinese vaccine import\lancet public health\submission data.dta", clear
cd "G:\My Drive\working paper\electoral cycle and chinese vaccine import\new data\"

* Verify cases per million (ma7_new_cases_pm) and deaths per thousand (ma7_new_deaths_pth)
capture confirm variable ma7_new_cases_pm
if _rc {
    capture confirm variable new_cases_smoothed_per_million
    if !_rc gen double ma7_new_cases_pm = new_cases_smoothed_per_million
}
capture confirm variable ma7_new_deaths_pth
if _rc {
    capture confirm variable new_deaths_smoothed_per_million
    if !_rc gen double ma7_new_deaths_pth = new_deaths_smoothed_per_million / 1000
}

* Global control macros
global CTRL_M1_RIVAL ""
global CTRL_M2_LONG  "ma7_new_cases_pm ma7_new_deaths_pth coverage"


********************************************************************************
* [Module 1] Baseline Trajectory Comparison: Western vs. Chinese Vaccines
*            (Pre-election z_100 and Post-election zp_100) + Combined Plot
********************************************************************************

* --- 1A. Pre-election countdown (z_100): Legend placed in upper-left blank space ---
preserve
keep if ddate <= td(31may2023)
rename ma7_western ma7_0
rename ma7_chinese ma7_1
reshape long ma7_, i(country_id ddate) j(is_chinese)
rename ma7_ ma7_vol
keep country_id ddate is_chinese z_100 ma7_vol $CTRL_M1_RIVAL

ppmlhdfe ma7_vol i.is_chinese##(c.z_100 c.z_100#c.z_100 c.z_100#c.z_100#c.z_100) ///
         $CTRL_M1_RIVAL, ///
         absorb(country_id#is_chinese) d vce(cluster country_id)
gen byte esample = e(sample)

* Asymptotic Wald tests
testparm i.is_chinese#(c.z_100 c.z_100#c.z_100 c.z_100#c.z_100#c.z_100)
scalar wald_p_1A = r(p)
testparm c.z_100#c.z_100 c.z_100#c.z_100#c.z_100
test (c.z_100#c.z_100 + 1.is_chinese#c.z_100#c.z_100 = 0) ///
     (c.z_100#c.z_100#c.z_100 + 1.is_chinese#c.z_100#c.z_100#c.z_100 = 0)

* [Wild Score Bootstrap tests - 1A] (Trajectory diff df=3 + individual nonlinearity df=2)
quietly poisson ma7_vol i.is_chinese##(c.z_100 c.z_100#c.z_100 c.z_100#c.z_100#c.z_100) ///
                $CTRL_M1_RIVAL i.country_id#i.is_chinese if esample, vce(cluster country_id)

boottest (1.is_chinese#c.z_100 = 0) ///
         (1.is_chinese#c.z_100#c.z_100 = 0) ///
         (1.is_chinese#c.z_100#c.z_100#c.z_100 = 0), ///
         weight(webb) reps(9999) seed(2026) nograph
scalar boot_chi2_1A = r(chi2)
scalar boot_p_1A    = r(p)

boottest (c.z_100#c.z_100 = 0) (c.z_100#c.z_100#c.z_100 = 0), ///
         weight(webb) reps(9999) seed(2026) nograph
scalar boot_w_chi2_1A = r(chi2)
scalar boot_w_p_1A    = r(p)
display as result "[M1 Pre - Western Nonlin]  Boot chi2(2) = " %6.2f scalar(boot_w_chi2_1A) " | p = " %6.4f scalar(boot_w_p_1A)

boottest (c.z_100#c.z_100 + 1.is_chinese#c.z_100#c.z_100 = 0) ///
         (c.z_100#c.z_100#c.z_100 + 1.is_chinese#c.z_100#c.z_100#c.z_100 = 0), ///
         weight(webb) reps(9999) seed(2026) nograph
scalar boot_c_chi2_1A = r(chi2)
scalar boot_c_p_1A    = r(p)
display as result "[M1 Pre - Chinese Nonlin]  Boot chi2(2) = " %6.2f scalar(boot_c_chi2_1A) " | p = " %6.4f scalar(boot_c_p_1A)

* Plot A
quietly poisson ma7_vol i.is_chinese##(c.z_100 c.z_100#c.z_100 c.z_100#c.z_100#c.z_100) ///
                $CTRL_M1_RIVAL i.country_id#i.is_chinese if esample, vce(cluster country_id)
margins, at(is_chinese=(0 1) z_100=(0(0.5)19)) predict(xb) saving(marg_base_z, replace)
use marg_base_z, clear

gen double pred_mu = exp(_margin)
gen double ci_lo   = exp(_ci_lb)
gen double ci_hi   = exp(_ci_ub)

twoway (rarea ci_lo ci_hi _at2 if _at1 == 0, color("16 118 224%18") lwidth(none)) ///
       (rarea ci_lo ci_hi _at2 if _at1 == 1, color("214 39 40%18")  lwidth(none)) ///
       (line pred_mu _at2 if _at1 == 0, lcolor("16 118 224") lwidth(medthick)) ///
       (line pred_mu _at2 if _at1 == 1, lcolor("214 39 40")  lwidth(medthick) lpattern(dash)), ///
       xscale(reverse range(0 19)) yscale(range(0 .)) xlabel(18(-3)0, labsize(small)) ///
       ylabel(#6, labsize(small) angle(horizontal)) ///
       title("A. Pre-Election Rollout Trajectories (z / 100)", size(medsmall) color(black)) ///
       ytitle("Expected Daily Volume (7-Day MA)", size(small)) ///
       xtitle("Time to Next Election (in 100 Days, z / 100)", size(small)) ///
       legend(order(3 "Western Vaccine ({&alpha})" 4 "Chinese Vaccine ({&beta})") ///
              rows(1) position(11) ring(0) size(small) region(lcolor(gs12) fcolor(white))) ///
       graphregion(color(white)) plotregion(color(white) lcolor(gs12)) ///
       name(g_z, replace)
restore


* --- 1B. Time since last election (zp_100): Legend turned off ---
preserve
keep if ddate <= td(31may2023)
rename ma7_western ma7_0
rename ma7_chinese ma7_1
reshape long ma7_, i(country_id ddate) j(is_chinese)
rename ma7_ ma7_vol
keep country_id ddate is_chinese zp_100 ma7_vol $CTRL_M1_RIVAL

ppmlhdfe ma7_vol i.is_chinese##(c.zp_100 c.zp_100#c.zp_100 c.zp_100#c.zp_100#c.zp_100) ///
         $CTRL_M1_RIVAL, ///
         absorb(country_id#is_chinese) d vce(cluster country_id)
gen byte esample = e(sample)

* Asymptotic Wald tests
testparm i.is_chinese#(c.zp_100 c.zp_100#c.zp_100 c.zp_100#c.zp_100#c.zp_100)
scalar wald_p_1B = r(p)
testparm c.zp_100#c.zp_100 c.zp_100#c.zp_100#c.zp_100
test (c.zp_100#c.zp_100 + 1.is_chinese#c.zp_100#c.zp_100 = 0) ///
     (c.zp_100#c.zp_100#c.zp_100 + 1.is_chinese#c.zp_100#c.zp_100#c.zp_100 = 0)

* [Wild Score Bootstrap tests - 1B] (Trajectory diff df=3 + individual nonlinearity df=2)
quietly poisson ma7_vol i.is_chinese##(c.zp_100 c.zp_100#c.zp_100 c.zp_100#c.zp_100#c.zp_100) ///
                $CTRL_M1_RIVAL i.country_id#i.is_chinese if esample, vce(cluster country_id)

boottest (1.is_chinese#c.zp_100 = 0) ///
         (1.is_chinese#c.zp_100#c.zp_100 = 0) ///
         (1.is_chinese#c.zp_100#c.zp_100#c.zp_100 = 0), ///
         weight(webb) reps(9999) seed(2026) nograph
scalar boot_chi2_1B = r(chi2)
scalar boot_p_1B    = r(p)

boottest (c.zp_100#c.zp_100 = 0) (c.zp_100#c.zp_100#c.zp_100 = 0), ///
         weight(webb) reps(9999) seed(2026) nograph
scalar boot_w_chi2_1B = r(chi2)
scalar boot_w_p_1B    = r(p)
display as result "[M1 Post - Western Nonlin] Boot chi2(2) = " %6.2f scalar(boot_w_chi2_1B) " | p = " %6.4f scalar(boot_w_p_1B)

boottest (c.zp_100#c.zp_100 + 1.is_chinese#c.zp_100#c.zp_100 = 0) ///
         (c.zp_100#c.zp_100#c.zp_100 + 1.is_chinese#c.zp_100#c.zp_100#c.zp_100 = 0), ///
         weight(webb) reps(9999) seed(2026) nograph
scalar boot_c_chi2_1B = r(chi2)
scalar boot_c_p_1B    = r(p)
display as result "[M1 Post - Chinese Nonlin] Boot chi2(2) = " %6.2f scalar(boot_c_chi2_1B) " | p = " %6.4f scalar(boot_c_p_1B)

* Plot B
quietly poisson ma7_vol i.is_chinese##(c.zp_100 c.zp_100#c.zp_100 c.zp_100#c.zp_100#c.zp_100) ///
                $CTRL_M1_RIVAL i.country_id#i.is_chinese if esample, vce(cluster country_id)
margins, at(is_chinese=(0 1) zp_100=(0(0.5)19)) predict(xb) saving(marg_base_zp, replace)
use marg_base_zp, clear

gen double pred_mu = exp(_margin)
gen double ci_lo   = exp(_ci_lb)
gen double ci_hi   = exp(_ci_ub)

twoway (rarea ci_lo ci_hi _at2 if _at1 == 0, color("16 118 224%18") lwidth(none)) ///
       (rarea ci_lo ci_hi _at2 if _at1 == 1, color("214 39 40%18")  lwidth(none)) ///
       (line pred_mu _at2 if _at1 == 0, lcolor("16 118 224") lwidth(medthick)) ///
       (line pred_mu _at2 if _at1 == 1, lcolor("214 39 40")  lwidth(medthick) lpattern(dash)), ///
       xscale(range(0 19)) yscale(range(0 .)) xlabel(0(3)18, labsize(small)) ///
       ylabel(#6, labsize(small) angle(horizontal)) ///
       title("B. Post-Election Rollout Trajectories (z' / 100)", size(medsmall) color(black)) ///
       ytitle("Expected Daily Volume (7-Day MA)", size(small)) ///
       xtitle("Time Since Last Election (in 100 Days, z' / 100)", size(small)) ///
       legend(off) ///
       graphregion(color(white)) plotregion(color(white) lcolor(gs12)) ///
       name(g_zp, replace)
restore


* --- 1C. Combine both plots and export ---
graph combine g_z g_zp, ///
    rows(2) ysize(8) xsize(7) ///
    imargin(2 2 2 2) ///
    graphregion(color(white)) ///
    note("Note: Country-by-platform FE. Shaded areas show 95% CIs.", size(vsmall))

graph export "Figure1.png", replace width(3200)


********************************************************************************
* [Module 2] Main Model with Controls and Year-Month FE (ym) + Combined Plot
********************************************************************************
capture restore

* --- 2A. Pre-election countdown (z_100) ---
preserve
keep if ddate <= td(31may2023)
rename ma7_western ma7_0
rename ma7_chinese ma7_1
reshape long ma7_, i(country_id ddate) j(is_chinese)
rename ma7_ ma7_vol

capture confirm variable ym
if _rc gen int ym = mofd(ddate)

keep country_id ddate ym is_chinese z_100 ma7_vol $CTRL_M2_LONG

* Control variables for internal poisson used by boottest
* (cases per million, deaths per thousand)
gen double _sc_cases  = ma7_new_cases_pm
gen double _sc_deaths = ma7_new_deaths_pth
local CTRL_BOOT "_sc_cases _sc_deaths coverage"

estimates clear

ppmlhdfe ma7_vol i.is_chinese##(c.z_100 c.z_100#c.z_100 c.z_100#c.z_100#c.z_100) ///
         $CTRL_M2_LONG, ///
         absorb(country_id#is_chinese ym) vce(cluster country_id)
estimates store pre_ym
gen byte esample_pre = e(sample)

* Asymptotic Wald tests
testparm i.is_chinese#(c.z_100 c.z_100#c.z_100 c.z_100#c.z_100#c.z_100)
scalar wald_p_2a1 = r(p)
testparm c.z_100#c.z_100 c.z_100#c.z_100#c.z_100
test (c.z_100#c.z_100 + 1.is_chinese#c.z_100#c.z_100 = 0) ///
     (c.z_100#c.z_100#c.z_100 + 1.is_chinese#c.z_100#c.z_100#c.z_100 = 0)

* [Wild Score Bootstrap tests - 2A] (Trajectory diff df=3 + individual nonlinearity df=2)
quietly poisson ma7_vol i.is_chinese##(c.z_100 c.z_100#c.z_100 c.z_100#c.z_100#c.z_100) ///
                `CTRL_BOOT' i.country_id#i.is_chinese i.ym if esample_pre, vce(cluster country_id)

boottest (1.is_chinese#c.z_100 = 0) ///
         (1.is_chinese#c.z_100#c.z_100 = 0) ///
         (1.is_chinese#c.z_100#c.z_100#c.z_100 = 0), ///
         weight(webb) reps(9999) seed(2026) nograph
scalar boot_chi2_2a1 = r(chi2)
scalar boot_p_2a1    = r(p)

boottest (c.z_100#c.z_100 = 0) (c.z_100#c.z_100#c.z_100 = 0), ///
         weight(webb) reps(9999) seed(2026) nograph
scalar boot_w_chi2_2a = r(chi2)
scalar boot_w_p_2a    = r(p)
display as result "[M2 Pre - Western Nonlin]  Boot chi2(2) = " %6.2f scalar(boot_w_chi2_2a) " | p = " %6.4f scalar(boot_w_p_2a)

boottest (c.z_100#c.z_100 + 1.is_chinese#c.z_100#c.z_100 = 0) ///
         (c.z_100#c.z_100#c.z_100 + 1.is_chinese#c.z_100#c.z_100#c.z_100 = 0), ///
         weight(webb) reps(9999) seed(2026) nograph
scalar boot_c_chi2_2a = r(chi2)
scalar boot_c_p_2a    = r(p)
display as result "[M2 Pre - Chinese Nonlin]  Boot chi2(2) = " %6.2f scalar(boot_c_chi2_2a) " | p = " %6.4f scalar(boot_c_p_2a)

estimates table pre_ym, b(%9.4f) star(0.10 0.05 0.01) stats(N r2_p)

* Plot A (X-axis 0-18, keep single legend)
quietly poisson ma7_vol i.is_chinese##(c.z_100 c.z_100#c.z_100 c.z_100#c.z_100#c.z_100) ///
                $CTRL_M2_LONG ///
                i.country_id#i.is_chinese i.ym if esample_pre, vce(robust)
margins, at(is_chinese=(0 1) z_100=(0(0.5)18)) predict(xb) saving(marg_ctrl_pre_ym, replace)
use marg_ctrl_pre_ym, clear

gen double pred_mu = exp(_margin)
gen double ci_lo   = exp(_ci_lb)
gen double ci_hi   = exp(_ci_ub)

twoway (rarea ci_lo ci_hi _at2 if _at1 == 0, color("16 118 224%18") lwidth(none)) ///
       (rarea ci_lo ci_hi _at2 if _at1 == 1, color("214 39 40%18")  lwidth(none)) ///
       (line pred_mu _at2 if _at1 == 0, lcolor("16 118 224") lwidth(medthick)) ///
       (line pred_mu _at2 if _at1 == 1, lcolor("214 39 40")  lwidth(medthick) lpattern(dash)), ///
       xscale(reverse range(0 18)) yscale(range(0 .)) xlabel(18(-3)0, labsize(small)) ///
       ylabel(#6, labsize(small) angle(horizontal)) ///
       title("A. Pre-Election Rollout Trajectories (z / 100)", size(medsmall) color(black)) ///
       ytitle("Expected Daily Volume (7-Day MA)", size(small)) ///
       xtitle("Time to Next Election (in 100 Days, z / 100)", size(small)) ///
       legend(order(3 "Western Vaccine ({&alpha})" 4 "Chinese Vaccine ({&beta})") ///
              rows(1) position(11) ring(0) size(small) region(lcolor(gs12) fcolor(white))) ///
       graphregion(color(white)) plotregion(color(white) lcolor(gs12)) ///
       name(g_ctrl_z, replace)
restore


* --- 2B. Time since last election (zp_100) ---
preserve
keep if ddate <= td(31may2023)
rename ma7_western ma7_0
rename ma7_chinese ma7_1
reshape long ma7_, i(country_id ddate) j(is_chinese)
rename ma7_ ma7_vol

capture confirm variable ym
if _rc gen int ym = mofd(ddate)

keep country_id ddate ym is_chinese zp_100 ma7_vol $CTRL_M2_LONG

* Control variables for internal poisson used by boottest
* (cases per million, deaths per thousand)
gen double _sc_cases  = ma7_new_cases_pm
gen double _sc_deaths = ma7_new_deaths_pth
local CTRL_BOOT "_sc_cases _sc_deaths coverage"

estimates clear

ppmlhdfe ma7_vol i.is_chinese##(c.zp_100 c.zp_100#c.zp_100 c.zp_100#c.zp_100#c.zp_100) ///
         $CTRL_M2_LONG, ///
         absorb(country_id#is_chinese ym) d vce(cluster country_id)
estimates store post_ym
gen byte esample_post = e(sample)
matrix b_post = e(b)
matrix V_post = e(V)
predict double _eta_post if esample_post == 1, xbd

* Asymptotic Wald tests
testparm i.is_chinese#(c.zp_100 c.zp_100#c.zp_100 c.zp_100#c.zp_100#c.zp_100)
scalar wald_p_2b1 = r(p)
testparm c.zp_100#c.zp_100 c.zp_100#c.zp_100#c.zp_100
test (c.zp_100#c.zp_100 + 1.is_chinese#c.zp_100#c.zp_100 = 0) ///
     (c.zp_100#c.zp_100#c.zp_100 + 1.is_chinese#c.zp_100#c.zp_100#c.zp_100 = 0)

* [Wild Score Bootstrap tests - 2B] (Trajectory diff df=3 + individual nonlinearity df=2)
quietly poisson ma7_vol i.is_chinese##(c.zp_100 c.zp_100#c.zp_100 c.zp_100#c.zp_100#c.zp_100) ///
                `CTRL_BOOT' i.country_id#i.is_chinese i.ym if esample_post, vce(cluster country_id)

boottest (1.is_chinese#c.zp_100 = 0) ///
         (1.is_chinese#c.zp_100#c.zp_100 = 0) ///
         (1.is_chinese#c.zp_100#c.zp_100#c.zp_100 = 0), ///
         weight(webb) reps(9999) seed(2026) nograph
scalar boot_chi2_2b1 = r(chi2)
scalar boot_p_2b1    = r(p)

boottest (c.zp_100#c.zp_100 = 0) (c.zp_100#c.zp_100#c.zp_100 = 0), ///
         weight(webb) reps(9999) seed(2026) nograph
scalar boot_w_chi2_2b = r(chi2)
scalar boot_w_p_2b    = r(p)
display as result "[M2 Post - Western Nonlin] Boot chi2(2) = " %6.2f scalar(boot_w_chi2_2b) " | p = " %6.4f scalar(boot_w_p_2b)

boottest (c.zp_100#c.zp_100 + 1.is_chinese#c.zp_100#c.zp_100 = 0) ///
         (c.zp_100#c.zp_100#c.zp_100 + 1.is_chinese#c.zp_100#c.zp_100#c.zp_100 = 0), ///
         weight(webb) reps(9999) seed(2026) nograph
scalar boot_c_chi2_2b = r(chi2)
scalar boot_c_p_2b    = r(p)
display as result "[M2 Post - Chinese Nonlin] Boot chi2(2) = " %6.2f scalar(boot_c_chi2_2b) " | p = " %6.4f scalar(boot_c_p_2b)

estimates table post_ym, b(%9.4f) star(0.10 0.05 0.01) stats(N r2_p)

* Plot B: Compute trajectory and 95% CIs directly from stored coefficients and VCE matrix
*         (X-axis 0-18, legend turned off)
gen double _poly_post = b_post[1, "zp_100"]*zp_100 ///
                      + b_post[1, "c.zp_100#c.zp_100"]*(zp_100^2) ///
                      + b_post[1, "c.zp_100#c.zp_100#c.zp_100"]*(zp_100^3) ///
                      + is_chinese * ( ///
                          b_post[1, "1.is_chinese#c.zp_100"]*zp_100 ///
                        + b_post[1, "1.is_chinese#c.zp_100#c.zp_100"]*(zp_100^2) ///
                        + b_post[1, "1.is_chinese#c.zp_100#c.zp_100#c.zp_100"]*(zp_100^3) ///
                      ) if esample_post == 1
gen double _base_post = _eta_post - _poly_post if esample_post == 1

quietly summarize _base_post if esample_post == 1 & is_chinese == 0, meanonly
scalar base0_post = r(mean)
quietly summarize _base_post if esample_post == 1 & is_chinese == 1, meanonly
scalar base1_post = r(mean)

clear
set obs 74
gen byte   is_chinese = (_n > 37)
gen double zp_100     = mod(_n - 1, 37) * 0.5
gen double eta_hat    = .
gen double eta_se     = .

local names "zp_100 c.zp_100#c.zp_100 c.zp_100#c.zp_100#c.zp_100 1.is_chinese#c.zp_100 1.is_chinese#c.zp_100#c.zp_100 1.is_chinese#c.zp_100#c.zp_100#c.zp_100"

forvalues i = 1/74 {
    local d  = is_chinese[`i']
    local z  = zp_100[`i']
    local z2 = `z'^2
    local z3 = `z'^3

    if `d' == 0 {
        local est = scalar(base0_post) + b_post[1, "zp_100"]*`z' + b_post[1, "c.zp_100#c.zp_100"]*`z2' + b_post[1, "c.zp_100#c.zp_100#c.zp_100"]*`z3'
        local weights "`z' `z2' `z3' 0 0 0"
    }
    else {
        local est = scalar(base1_post) ///
                  + (b_post[1, "zp_100"] + b_post[1, "1.is_chinese#c.zp_100"])*`z' ///
                  + (b_post[1, "c.zp_100#c.zp_100"] + b_post[1, "1.is_chinese#c.zp_100#c.zp_100"])*`z2' ///
                  + (b_post[1, "c.zp_100#c.zp_100#c.zp_100"] + b_post[1, "1.is_chinese#c.zp_100#c.zp_100#c.zp_100"])*`z3'
        local weights "`z' `z2' `z3' `z' `z2' `z3'"
    }

    local var_sum = 0
    forvalues r = 1/6 {
        local nr : word `r' of `names'
        local wr : word `r' of `weights'
        local cr = colnumb(V_post, "`nr'")
        forvalues c = 1/6 {
            local nc : word `c' of `names'
            local wc : word `c' of `weights'
            local cc = colnumb(V_post, "`nc'")
            if `cr' > 0 & `cc' > 0 {
                local var_sum = `var_sum' + (`wr') * (`wc') * V_post[`cr', `cc']
            }
        }
    }

    replace eta_hat = `est' in `i'
    replace eta_se  = sqrt(max(0, `var_sum')) in `i'
}

gen double pred_mu = exp(eta_hat)
gen double ci_lo   = exp(eta_hat - invnormal(0.975) * eta_se)
gen double ci_hi   = exp(eta_hat + invnormal(0.975) * eta_se)

twoway (rarea ci_lo ci_hi zp_100 if is_chinese == 0, color("16 118 224%18") lwidth(none)) ///
       (rarea ci_lo ci_hi zp_100 if is_chinese == 1, color("214 39 40%18")  lwidth(none)) ///
       (line pred_mu zp_100 if is_chinese == 0, lcolor("16 118 224") lwidth(medthick)) ///
       (line pred_mu zp_100 if is_chinese == 1, lcolor("214 39 40")  lwidth(medthick) lpattern(dash)), ///
       xscale(range(0 18)) yscale(range(0 .)) xlabel(0(3)18, labsize(small)) ///
       ylabel(#6, labsize(small) angle(horizontal)) ///
       title("B. Post-Election Rollout Trajectories (z' / 100)", size(medsmall) color(black)) ///
       ytitle("Expected Daily Volume (7-Day MA)", size(small)) ///
       xtitle("Time Since Last Election (in 100 Days, z' / 100)", size(small)) ///
       legend(off) ///
       graphregion(color(white)) plotregion(color(white) lcolor(gs12)) ///
       name(g_ctrl_zp, replace)
restore


* --- 2C. Combine both controlled trajectory plots and export (shared legend and note) ---
graph combine g_ctrl_z g_ctrl_zp, ///
    rows(2) ysize(8) xsize(7) ///
    imargin(2 2 2 2) ///
    graphregion(color(white)) ///
    note("Note: Controls for new cases per million, new deaths per thousand, coverage, country-by-platform FE, and year-month FE. Shaded areas show 95% CIs.", size(vsmall))

graph export "Figure 3.png", replace width(3200)


********************************************************************************
* [Summary Output] Wild Score Bootstrap Joint Test Summary (Webb, 9999 reps)
********************************************************************************
display _newline as result "=== [Modules 1 & 2] Wild Score Bootstrap Test Summary ==="
display "M1 Pre  (z_100)  | Diff chi2(3) = " %6.2f scalar(boot_chi2_1A)  " [p=" %6.4f scalar(boot_p_1A)  "] | West chi2(2) = " %6.2f scalar(boot_w_chi2_1A) " [p=" %6.4f scalar(boot_w_p_1A) "] | Chin chi2(2) = " %6.2f scalar(boot_c_chi2_1A) " [p=" %6.4f scalar(boot_c_p_1A) "]"
display "M1 Post (zp_100) | Diff chi2(3) = " %6.2f scalar(boot_chi2_1B)  " [p=" %6.4f scalar(boot_p_1B)  "] | West chi2(2) = " %6.2f scalar(boot_w_chi2_1B) " [p=" %6.4f scalar(boot_w_p_1B) "] | Chin chi2(2) = " %6.2f scalar(boot_c_chi2_1B) " [p=" %6.4f scalar(boot_c_p_1B) "]"
display "M2 Pre  (z_100)  | Diff chi2(3) = " %6.2f scalar(boot_chi2_2a1) " [p=" %6.4f scalar(boot_p_2a1) "] | West chi2(2) = " %6.2f scalar(boot_w_chi2_2a) " [p=" %6.4f scalar(boot_w_p_2a) "] | Chin chi2(2) = " %6.2f scalar(boot_c_chi2_2a) " [p=" %6.4f scalar(boot_c_p_2a) "]"
display "M2 Post (zp_100) | Diff chi2(3) = " %6.2f scalar(boot_chi2_2b1) " [p=" %6.4f scalar(boot_p_2b1) "] | West chi2(2) = " %6.2f scalar(boot_w_chi2_2b) " [p=" %6.4f scalar(boot_w_p_2b) "] | Chin chi2(2) = " %6.2f scalar(boot_c_chi2_2b) " [p=" %6.4f scalar(boot_c_p_2b) "]"