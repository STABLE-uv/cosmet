# Dissipation of the test substance after each application

`fit_dissipation()` fits first-order (SFO, single first-order)
dissipation to the concentrations measured after each application in a
[`meso_exposure()`](https://stable-uv.github.io/cosmet/reference/meso_exposure.md)
object, and derives the rate constant, the half-life (DT50) and the
DT90.

## Usage

``` r
fit_dissipation(
  x,
  method = "log_linear",
  by = "treatment",
  k_by = "period",
  periods = NULL,
  level = 0.95,
  substance = NULL,
  compartment = NULL
)
```

## Arguments

- x:

  A `meso_exposure` object.

- method:

  `"log_linear"` (default): least squares regression of ln C on the time
  since the application; `"nonlinear"`: nonlinear least squares of C
  itself ([`stats::nls()`](https://rdrr.io/r/stats/nls.html)), started
  from the log-linear fit.

- by:

  `"treatment"` (default): one fit per treatment, with the values of all
  its mesocosms; `"mesocosm"`: one fit per mesocosm.

- k_by:

  `"period"` (default): a rate constant for each application, from the
  values of its period alone; `"series"`: one rate constant for all the
  applications, with an initial concentration for each.

- periods:

  The application periods to fit (whole numbers: 1 for the period after
  the first application of each treatment, 2 after the second, ...), or
  `NULL` (default) for all of them. A treatment with fewer applications
  has no rows for the periods it lacks.

- level:

  Confidence level of the intervals (default 0.95).

- substance, compartment:

  The substance and the compartment of `x` to use (defaults: the applied
  substance, and the only compartment; required when `x` has several).

## Value

An object of class `meso_dissipation`: a list with

- `estimates`: one row per treatment (or mesocosm) and period, with
  `treatment`, `concentration`, `mesocosm` (with `by = "mesocosm"`),
  `period`, `application` (its time), `n` (values used), `n_times`
  (distinct sampling times), `df` (residual degrees of freedom of the
  fit), `c0` (fitted concentration right after the application, in the
  unit of `x`), `nominal` (the nominal concentration that the
  application adds, from `x$applications`), `c0_pct_nominal` (100 `c0` /
  `nominal`; `NA` when the nominal concentration is unknown or zero),
  `k`, `k_se`, `k_lower` and `k_upper` (per `time_unit`), `dt50`,
  `dt50_lower`, `dt50_upper` and `dt90` (in `time_unit`), `status` and
  `reason`. With `k_by = "series"`, `k`, its intervals, the DT50 and the
  DT90 repeat in the rows of each treatment (or mesocosm);

- `fitted`: the values used, with their fitted values;

- `settings`: the options and what
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`calc_twa()`](https://stable-uv.github.io/cosmet/reference/calc_twa.md)
  and
  [`plot_exposure()`](https://stable-uv.github.io/cosmet/reference/plot_exposure.md)
  need from `x`;

- `diagnostics`: the samples left out (`excluded`) and their number.

## Details

After application \\p\\, made at time \\t_p\\, the concentration follows
\$\$C(t) = C\_{0,p}\\ e^{-k (t - t_p)}, \qquad t_p \le t \<
t\_{p+1},\$\$ where \\C\_{0,p}\\ is the concentration right after the
application and \\k\\ the first-order rate constant; then \\DT\_{50} =
\ln 2 / k\\ and \\DT\_{90} = \ln 10 / k\\ (FOCUS 2014, section 4.2.1).
The fits use the treated mesocosms and the samples with a positive
value; controls, zeros and missing values are left out (see
`diagnostics$excluded`).

The log-linear regression fits \\\ln C = a_p - k (t - t_p)\\ by least
squares, so \\C\_{0,p} = e^{a_p}\\ is on the scale of the geometric
mean. The logarithm gives the same relative weight to all
concentrations; FOCUS (2014, section 6.1.3) recommends fits of the
untransformed concentrations (`method = "nonlinear"`), because the
transformation changes the weight of each value and can lengthen the
DT50 when the decline is fast at first and slower later.

With `k_by = "period"` each period is fitted separately, with its own
residual variance; with `k_by = "series"` all the periods of a treatment
(or mesocosm) are fitted together. Each treatment follows its own
schedule of applications (see
[`meso_exposure()`](https://stable-uv.github.io/cosmet/reference/meso_exposure.md)).

`c0_pct_nominal` compares \\C\_{0,p}\\ with the nominal concentration
that the application adds: after the first application it measures the
dosing; after later ones it also includes what remained of the earlier
applications, so it can exceed 100 %.

## Uncertainty

The intervals of \\k\\ are Wald confidence intervals with the \\t\\
distribution and the residual degrees of freedom of the fit (`df`);
those of the DT50 invert them. They include only the uncertainty of the
parameters, given the model. When the lower limit of \\k\\ is not
positive, the data are compatible with no dissipation and the upper
limit of the DT50 is `Inf`.

## Estimates not available

Estimates that cannot be computed are `NA`, with the cause in `status`
and `reason`: `"not_estimable"` (fewer than two sampling times with a
positive value, or a nonlinear fit that did not converge),
`"no_decline"` (the fitted \\k\\ is not positive, so there is no DT50)
and `"no_uncertainty"` (no residual degrees of freedom, so no
intervals). Otherwise `status` is `"ok"`.

## References

FOCUS (2014). *Generic guidance for estimating persistence and
degradation kinetics from environmental fate studies on pesticides in EU
registration*, version 1.1 (18 December 2014). Update of the report of
the FOCUS Work Group on Degradation Kinetics, EC document reference
Sanco/10058/2005 version 2.0 (2006).

Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
fungicide azoxystrobin in two habitats representative of Mediterranean
coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267,
106828.
[doi:10.1016/j.aquatox.2023.106828](https://doi.org/10.1016/j.aquatox.2023.106828)

## See also

[`meso_exposure()`](https://stable-uv.github.io/cosmet/reference/meso_exposure.md),
[`predict.meso_dissipation()`](https://stable-uv.github.io/cosmet/reference/predict.meso_dissipation.md),
[`calc_twa()`](https://stable-uv.github.io/cosmet/reference/calc_twa.md),
[`plot_exposure()`](https://stable-uv.github.io/cosmet/reference/plot_exposure.md).

## Examples

``` r
expo <- subset(azoxy_exposure, habitat == "eutrophic_lake")
e <- meso_exposure(expo, control = "0", applications = c(0, 14),
                   mesocosm_col = "mesocosm", time_col = "day",
                   treatment_col = "concentration",
                   concentration_col = "concentration",
                   value_col = "azoxystrobin", timing_col = "timing",
                   unit = "µg/L")
dis <- fit_dissipation(e)
dis
#> <meso_dissipation>
#> First-order dissipation: log-linear regression of ln C; one rate constant per application; one fit per treatment
#> 95% confidence intervals (Wald, parameter uncertainty only; those of k in $estimates); k per d, DT50 and DT90 in d
#>  treatment period n C0 (% nominal) k      DT50 DT50 CI      DT90 status
#>  2 µg/L    1      9 2 (100%)       0.0582 11.9 [10.2, 14.3] 39.6 ok    
#>  2 µg/L    2      9 2.4 (120%)     0.0392 17.7 [14.6, 22.3] 58.7 ok    
#>  20 µg/L   1      9 20 (100%)      0.075  9.24 [7.46, 12.2] 30.7 ok    
#>  20 µg/L   2      9 20.4 (102%)    0.0546 12.7 [10.6, 15.7] 42.2 ok    
#>  200 µg/L  1      9 198 (99%)      0.0764 9.07 [7.41, 11.7] 30.1 ok    
#>  200 µg/L  2      9 217 (108%)     0.0618 11.2 [8.96, 15]   37.3 ok    
dis$estimates[c("treatment", "period", "k", "dt50", "dt50_lower", "dt50_upper")]
#>   treatment period          k      dt50 dt50_lower dt50_upper
#> 1         2      1 0.05819333 11.911110  10.199219   14.31358
#> 2         2      2 0.03921850 17.673986  14.624670   22.32987
#> 3        20      1 0.07497914  9.244534   7.458426   12.15546
#> 4        20      2 0.05461117 12.692406  10.631099   15.74533
#> 5       200      1 0.07644706  9.067022   7.406779   11.68659
#> 6       200      2 0.06176298 11.222696   8.956935   15.02292

# Untransformed concentrations, as recommended by FOCUS (2014)
fit_dissipation(e, method = "nonlinear")
#> <meso_dissipation>
#> First-order dissipation: nonlinear least squares of C; one rate constant per application; one fit per treatment
#> 95% confidence intervals (Wald, parameter uncertainty only; those of k in $estimates); k per d, DT50 and DT90 in d
#>  treatment period n C0 (% nominal) k      DT50 DT50 CI      DT90 status
#>  2 µg/L    1      9 1.98 (99%)     0.0561 12.4 [10.2, 15.6] 41   ok    
#>  2 µg/L    2      9 2.5 (125%)     0.0452 15.3 [11.5, 23.1] 50.9 ok    
#>  20 µg/L   1      9 20.3 (102%)    0.0769 9.01 [6.73, 13.6] 29.9 ok    
#>  20 µg/L   2      9 20.3 (102%)    0.052  13.3 [9.85, 20.6] 44.3 ok    
#>  200 µg/L  1      9 190 (95%)      0.0681 10.2 [8.29, 13.2] 33.8 ok    
#>  200 µg/L  2      9 225 (113%)     0.0698 9.93 [7.3, 15.5]  33   ok    
```
