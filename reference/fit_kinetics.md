# Degradation kinetics of FOCUS

`fit_kinetics()` fits the kinetic models of FOCUS (2014) to the values
of a substance in one compartment (or in the sum of several, such as the
whole water-sediment system) of a
[`meso_exposure()`](https://stable-uv.github.io/cosmet/reference/meso_exposure.md)
object: SFO (single first-order), FOMC (first-order multi-compartment,
or Gustafson-Holden), DFOP (double first-order in parallel) and HS
(hockey-stick) for the applied substance, and SFO-SFO for the applied
substance and one metabolite. For each model it gives the parameters,
the DT50 and DT90 with intervals, the chi-square error of FOCUS and the
t-tests of the rate constants, so that the models can be compared.

## Usage

``` r
fit_kinetics(
  x,
  models = c("SFO", "FOMC", "DFOP"),
  substance = NULL,
  compartment = NULL,
  metabolite = NULL,
  by = "treatment",
  periods = NULL,
  level = 0.95,
  chi2_threshold = 15
)
```

## Arguments

- x:

  A `meso_exposure` object.

- models:

  The parent models to fit: any of `"SFO"`, `"FOMC"`, `"DFOP"` and
  `"HS"` (default the first three). With `metabolite`, only `"SFO"`.

- substance:

  The substance to fit; defaults to the applied one (the parent of `x`).

- compartment:

  The compartment to fit, or several compartments whose values are added
  (for example `c("water", "sediment")` for the whole water-sediment
  system), which then need the same unit. Required when `x` has more
  than one compartment.

- metabolite:

  A metabolite of the substance to fit together with it in the SFO-SFO
  model (formation from the parent with fraction `ff`, and first-order
  decline), or `NULL` (default). For other models, and for more
  metabolites or compartments, see
  [`to_mkin()`](https://stable-uv.github.io/cosmet/reference/to_mkin.md).

- by:

  `"treatment"` (default): one fit per treatment, with the values of all
  its mesocosms (FOCUS fits the replicates individually); `"mesocosm"`:
  one fit per mesocosm.

- periods:

  The application periods to fit (whole numbers), or `NULL` (default)
  for all of them. Each period is fitted separately, with time counted
  from its application.

- level:

  Confidence level of the intervals (default 0.95).

- chi2_threshold:

  Chi-square error (%) below which a fit is acceptable by that criterion
  (default 15, as in FOCUS 2014, section 7.1.2.1; it is guidance, not an
  absolute cut-off).

## Value

An object of class `meso_kinetics`: a list with

- `endpoints`: one row per treatment (or mesocosm), period and model,
  with `treatment`, `concentration`, `mesocosm` (with
  `by = "mesocosm"`), `period`, `application`, `substance`,
  `compartment`, `model`, `n` (values used), `n_censored`, `n_times`,
  `df`, `m0`, `rss`, `sigma`, `aic`, `chi2_err` (%), `chi2_ok`,
  `t_test_p` (largest p of the rate constants), `dt50`, `dt50_lower`,
  `dt50_upper`, `dt90`, `dt90_lower`, `dt90_upper`, `dt50_back`,
  `dt50_k1`, `dt50_k2` (in `time_unit`), `status` and `reason`;

- `parameters`: one row per fit and parameter, with `estimate`, `se`,
  `lower`, `upper`, `t_value` and `p_value`;

- `metabolites`: with `metabolite`, one row per fit with `ff` (and its
  interval), `k`, `dt50` (and its interval), `dt90`, `t_max` and `c_max`
  (time and value of the largest amount of the metabolite), `chi2_err`
  and `chi2_ok`; otherwise `NULL`;

- `fitted`: the values used, with the fitted value of each model;

- `settings` and `diagnostics` (values left out).

## Details

The models give the amount or concentration at time \\t\\ after the
application (FOCUS 2014, chapter 5):

- SFO: \\M = M_0 e^{-k t}\\, with \\DT_x = -\ln(1 - x/100) / k\\;

- FOMC: \\M = M_0 / (t / \beta + 1)^\alpha\\, with \\DT_x = \beta ((1 -
  x/100)^{-1/\alpha} - 1)\\;

- DFOP: \\M = M_0 (g e^{-k_1 t} + (1 - g) e^{-k_2 t})\\, with \\k_1 \>
  k_2\\ (the fast and the slow phase) and \\DT_x\\ found numerically;

- HS: \\M = M_0 e^{-k_1 t}\\ up to the breakpoint \\t_b\\, and \\M = M_0
  e^{-k_1 t_b} e^{-k_2 (t - t_b)}\\ after it;

- SFO-SFO: the parent follows SFO with rate \\k_P\\, and the metabolite,
  which starts at zero, \\dM/dt = f\\f\\k_P P - k_M M\\, so that \\M =
  f\\f\\k_P P_0 (e^{-k_P t} - e^{-k_M t}) / (k_M - k_P)\\.

The parameters are estimated by least squares on the untransformed
values, with all the replicates and one error variance (FOCUS 2014,
section 6.1.3), optimising the rate constants on the log scale and \\g\\
and \\f\\f\\ on the logit scale
([`stats::nlminb()`](https://rdrr.io/r/stats/nlminb.html), from several
starting values). Values censored by
[`meso_exposure()`](https://stable-uv.github.io/cosmet/reference/meso_exposure.md)
(`below_limit = "censored"`) enter instead a normal likelihood as the
probability of lying below the LOD or between the LOD and the LOQ (a
Tobit model), which is maximised; the chi-square error then uses only
the values with a number.

The chi-square error is the smallest error, as a percentage of the mean
of the observed means, at which the fit passes the chi-square test at
the 5 % level, computed from the means of the replicates at each time
with degrees of freedom equal to the number of times minus the number of
parameters (FOCUS 2014, section 6.3.1.2). The t-test checks that each
rate constant is above zero (one-sided; FOCUS 2014, section 6.3.1.3,
requires p \< 0.05, or \< 0.10 in water-sediment studies). For the
metabolite, the parameters are \\f\\f\\ and \\k_M\\, and its values at
the application, where the model fixes it at zero, are left out of its
chi-square error (FOCUS 2014, section 8.4.3, for the time-0 value of
zero; mkin does the same); zeros there are also left out of the fit, as
they carry no information.

For the bi-phasic models, `dt50_back` is the DT90 divided by \\\ln 10 /
\ln 2 \approx 3.32\\, the first-order half-life that FOCUS (2014,
section 7.1.2.1) recommends for modelling when the DT90 is reached in
the study; `dt50_k1` and `dt50_k2` are the half-lives of the two phases
of DFOP and HS (the slow phase is the other option of FOCUS).

## Uncertainty

The intervals of the parameters are Wald intervals on the scale of
optimisation, transformed back, with the \\t\\ distribution (normal for
maximum-likelihood fits). Those of the DT50 and DT90 come from the delta
method on the log scale. They include only the uncertainty of the
parameters, given the model and its error structure.

## Estimates not available

A fit that cannot be done (fewer values than parameters, or an
optimisation that fails) is `NA` with `status` `"not_estimable"` and the
cause in `reason`; a fit without residual degrees of freedom has no
intervals (`"no_uncertainty"`). A rate constant driven to zero by the
fit (a million times smaller than the largest) is named in `reason`; for
the metabolite, its DT50 and DT90 are then `Inf`, and `c_max` the amount
it would build up to, \\f\\f\\M_0\\.

## References

FOCUS (2014). *Generic guidance for estimating persistence and
degradation kinetics from environmental fate studies on pesticides in EU
registration*, version 1.1 (18 December 2014). Update of the report of
the FOCUS Work Group on Degradation Kinetics, EC document reference
Sanco/10058/2005 version 2.0 (2006).

## See also

[`meso_exposure()`](https://stable-uv.github.io/cosmet/reference/meso_exposure.md),
[`fit_water_sediment()`](https://stable-uv.github.io/cosmet/reference/fit_water_sediment.md),
[`plot_kinetics()`](https://stable-uv.github.io/cosmet/reference/plot_kinetics.md),
[`to_mkin()`](https://stable-uv.github.io/cosmet/reference/to_mkin.md),
[`fit_dissipation()`](https://stable-uv.github.io/cosmet/reference/fit_dissipation.md)
(SFO by application period with a log-linear option).

## Examples

``` r
# Parent in the whole system of a water-sediment study (% of the applied)
ws <- meso_exposure(subset(water_sediment, system == "pond"), control = NULL,
                    applications = 0, mesocosm_col = NULL, time_col = "day",
                    treatment_col = NULL, substance_col = "substance",
                    compartment_col = "compartment", parent = "parent",
                    unit = "% applied", limit_col = "limit", lod_col = "lod",
                    loq_col = "loq", below_limit = "focus")
k <- fit_kinetics(ws, models = c("SFO", "FOMC", "DFOP"),
                  compartment = c("water", "sediment"))
k
#> <meso_kinetics>
#> parent in water + sediment; models SFO, FOMC, DFOP; one fit per treatment and application period
#> 
#> treated period 1 (application at 0)
#>  model chi2 err % t-test p DT50 (d)          DT90 (d) DT50 for modelling (d)
#>  SFO   4.95       2e-10    36.3 [31, 42.5]   121      36.3                  
#>  FOMC  4.51       -        32.6 [26.7, 39.9] 171      51.3                  
#>  DFOP  2.42       -        31                120      36.3                  
#>   DFOP: no_uncertainty (no residual degrees of freedom or a singular fit: no intervals)
#> 
#> Intervals: 95 %; chi2 error acceptable below 15 % (FOCUS guidance)
k$endpoints[c("model", "chi2_err", "dt50", "dt50_lower", "dt50_upper", "dt90")]
#>   model chi2_err     dt50 dt50_lower dt50_upper     dt90
#> 1   SFO 4.951348 36.31985   31.01360   42.53397 120.6519
#> 2  FOMC 4.512091 32.64721   26.70288   39.91481 170.5090
#> 3  DFOP 2.419125 31.01199         NA         NA 120.4239

# Parent and metabolite M1 in the whole system, SFO-SFO
fit_kinetics(ws, models = "SFO", metabolite = "M1",
             compartment = c("water", "sediment"))$metabolites
#>   treatment concentration period application substance metabolite
#> 1   treated            NA      1           0    parent         M1
#>      compartment   model  n        ff  ff_lower  ff_upper          k     dt50
#> 1 water+sediment SFO-SFO 18 0.7409034 0.4480623 0.9096889 0.02258019 30.69714
#>   dt50_lower dt50_upper     dt90    t_max    c_max chi2_err chi2_ok
#> 1   18.74017   50.28311 101.9737 48.12518 24.32074 7.029034    TRUE
#>       t_test_p status reason
#> 1 0.0001303653     ok   <NA>
```
