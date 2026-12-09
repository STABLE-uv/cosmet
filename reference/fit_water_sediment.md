# Degradation and transfer in a water-sediment system

`fit_water_sediment()` fits the two-compartment model of FOCUS (2014,
Level P-II) to the amounts of a substance in the water and in the
sediment of a
[`meso_exposure()`](https://stable-uv.github.io/cosmet/reference/meso_exposure.md)
object: first-order degradation in each compartment and first-order
transfer between them. It separates the degradation in the water and in
the sediment (DegT50) from the disappearance from the water (which mixes
degradation and transfer to the sediment), gives the degradation in the
whole system and the largest amount in the sediment.

## Usage

``` r
fit_water_sediment(
  x,
  substance = NULL,
  water = "water",
  sediment = "sediment",
  back_transfer = TRUE,
  by = "treatment",
  periods = NULL,
  level = 0.95,
  chi2_threshold = 15
)
```

## Arguments

- x:

  A `meso_exposure` object with the substance in the water and in the
  sediment, in the same unit of amount (for example the percentage of
  the applied radioactivity).

- substance:

  The substance; defaults to the applied one.

- water, sediment:

  Names of the compartments of `x` with the water (the water column) and
  the sediment (defaults `"water"` and `"sediment"`).

- back_transfer:

  `TRUE` (default) to fit the transfer from the sediment back to the
  water; `FALSE` to fix it at zero.

- by, periods, level, chi2_threshold:

  As in
  [`fit_kinetics()`](https://stable-uv.github.io/cosmet/reference/fit_kinetics.md).

## Value

An object of class `meso_water_sediment`: a list with

- `endpoints`: one row per treatment (or mesocosm) and period with the
  group columns, `period`, `application`, `substance`, `n_water`,
  `n_sediment`, `df`, `m0`, `rss`, `sigma`, `aic`, `degt50_water` (and
  `_lower`, `_upper`), `degt50_sediment` (and its interval),
  `dt50_system` (and its interval), `dt90_system`, `dist50_water` (and
  its interval), `dist90_water`, `t_max_sediment`, `max_sediment` (in
  the unit of `x`), `max_sediment_pct` (percentage of `m0`),
  `chi2_err_water`, `chi2_err_sediment`, `chi2_ok`, `max_cor`,
  `t_test_p` (largest p of \\k_w\\ and \\k_s\\), `p_back_transfer`,
  `status` and `reason`;

- `parameters`: `m0`, `k_water`, `k_sediment`, `r_water_sediment` and
  `r_sediment_water` with standard errors, intervals and t-tests;

- `fitted`: the values used, with their fitted values;

- `settings` and `diagnostics`.

## Details

After an application to the water, the amounts in the water, \\M_w\\,
and in the sediment, \\M_s\\, follow (FOCUS 2014, section 10.3, Box
10-2) \$\$dM_w/dt = -k_w M_w - r\_{ws} M_w + r\_{sw} M_s,\$\$
\$\$dM_s/dt = r\_{ws} M_w - k_s M_s - r\_{sw} M_s,\$\$ with \\M_w(0) =
M_0\\ and \\M_s(0) = 0\\, where \\k_w\\ and \\k_s\\ are the degradation
rate constants and \\r\_{ws}\\ and \\r\_{sw}\\ the transfer rate
constants. The solution is a sum of two exponentials, with the
eigenvalues of the system. The parameters are estimated by least
squares, with the water and sediment values together and one error
variance (the rate constants on the log scale).

The endpoints are the degradation half-lives in the water and in the
sediment, \\\ln 2 / k_w\\ and \\\ln 2 / k_s\\ (DegT50); the DT50 and
DT90 of the whole system, from \\M_w + M_s\\; the DT50 and DT90 of the
disappearance from the water, from \\M_w\\; and the time and amount of
the largest amount in the sediment. The one-compartment fits of FOCUS
Level P-I (the whole system, or the water alone) are those of
[`fit_kinetics()`](https://stable-uv.github.io/cosmet/reference/fit_kinetics.md)
with `compartment = c("water", "sediment")` or `compartment = "water"`.

FOCUS (2014, section 10.3) accepts a Level P-II fit when the degradation
rates in both compartments differ from zero by the t-test (p \< 0.10 in
water-sediment studies) and, to use the sediment DegT50, when the back
transfer is above zero; `t_test_p` and `p_back_transfer` report these
tests. The chi-square errors of the water and of the sediment count
three and two parameters with back transfer (\\M_0\\, \\k_w\\,
\\r\_{sw}\\; \\k_s\\, \\r\_{ws}\\), and two and two without it (a
transfer counts for the compartment it goes to, as in mkin). They leave
out the sediment values at the application, where the model fixes the
sediment at zero; zeros there are also left out of the fit, as they
carry no information.

A rate constant driven to zero by the fit (a million times smaller than
the largest) cannot be told apart from zero with these data: its DegT50
is `Inf`, and `reason` says so. `max_cor`, the largest correlation
between the estimates of the rate constants, tells how far the data
separate degradation from transfer: values near 1 mean that the DegT50
in water and in sediment are poorly identified even when the fit is
good.

## Uncertainty

As in
[`fit_kinetics()`](https://stable-uv.github.io/cosmet/reference/fit_kinetics.md):
Wald intervals on the log scale of the rate constants, and delta-method
intervals for the times; parameter uncertainty only. Models with back
transfer are often poorly identified, with very wide intervals of
\\r\_{sw}\\.

## References

FOCUS (2014). *Generic guidance for estimating persistence and
degradation kinetics from environmental fate studies on pesticides in EU
registration*, version 1.1 (18 December 2014), chapter 10.

OECD (2002). *Test No. 308: Aerobic and Anaerobic Transformation in
Aquatic Sediment Systems*. OECD Guidelines for the Testing of Chemicals,
Section 3. OECD Publishing, Paris.
[doi:10.1787/9789264070523-en](https://doi.org/10.1787/9789264070523-en)

## See also

[`fit_kinetics()`](https://stable-uv.github.io/cosmet/reference/fit_kinetics.md),
[`plot_kinetics()`](https://stable-uv.github.io/cosmet/reference/plot_kinetics.md),
[`plot_mass_balance()`](https://stable-uv.github.io/cosmet/reference/plot_mass_balance.md).

## Examples

``` r
ws <- meso_exposure(subset(water_sediment, system == "pond"), control = NULL,
                    applications = 0, mesocosm_col = NULL, time_col = "day",
                    treatment_col = NULL, substance_col = "substance",
                    compartment_col = "compartment", parent = "parent",
                    unit = "% applied", limit_col = "limit", lod_col = "lod",
                    loq_col = "loq", below_limit = "focus")
p2 <- fit_water_sediment(ws)
p2
#> <meso_water_sediment>
#> parent in water and sediment; two-compartment model (FOCUS Level P-II), with back transfer
#> 
#> treated period 1 (application at 0)
#>  endpoint                      value                        
#>  DegT50 water                  23.3 [16.9, 32.1] d          
#>  DegT50 sediment               55.7 [32.7, 94.9] d          
#>  DT50 whole system             33.2 [27.9, 39.6] d          
#>  DT90 whole system             142 d                        
#>  DT50 disappearance from water 8.83 [7.86, 9.93] d          
#>  Largest amount in sediment    40.5 (40.6 % of M0) at 24.4 d
#> chi2 error: water 5.72 %, sediment 2.49 %; t-test of the degradation rates: p = 0.00031; back transfer: p = 0.031
#> Largest correlation between the estimates of the rates: 0.764
p2$endpoints[c("degt50_water", "degt50_sediment", "dt50_system",
               "dist50_water", "max_sediment")]
#>   degt50_water degt50_sediment dt50_system dist50_water max_sediment
#> 1     23.28345         55.6994    33.20566     8.831406     40.48292
```
