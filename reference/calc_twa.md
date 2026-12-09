# Time-weighted average concentrations

`calc_twa()` computes the time-weighted average (TWA) concentration of
the test substance over time windows that start at the first application
of each treatment (or at a given time), from the measured concentrations
(trapezoidal rule) or from the curves of
[`fit_dissipation()`](https://stable-uv.github.io/cosmet/reference/fit_dissipation.md),
also as a percentage of the nominal concentration.

## Usage

``` r
calc_twa(
  x,
  windows,
  method = "trapezoid",
  fit = NULL,
  start = NULL,
  by = NULL,
  substance = NULL,
  compartment = NULL,
  model = NULL
)
```

## Arguments

- x:

  A `meso_exposure` object.

- windows:

  Lengths of the time windows, on the time scale of `x` (for example
  `c(7, 14, 21, 56)`; no default).

- method:

  `"trapezoid"` (default): linear interpolation between the measured
  concentrations; `"model"`: exact integral of the fitted curves of
  `fit`.

- fit:

  With `method = "model"`, the result of `fit_dissipation(x)`, or of
  [`fit_kinetics()`](https://stable-uv.github.io/cosmet/reference/fit_kinetics.md)
  for the same substance (the applied one, or the metabolite of an
  SFO-SFO fit) and compartment.

- start:

  Start of the windows: `NULL` (default) for the first application of
  each treatment, or a time, the same for all the treatments.

- by:

  `"treatment"` (TWA of the mean concentration of each treatment) or
  `"mesocosm"` (TWA of each mesocosm). Defaults to `"treatment"` with
  `method = "trapezoid"` and to the `by` of `fit` with
  `method = "model"`.

- substance, compartment:

  The substance and the compartment of `x` to use (defaults: the applied
  substance, and the only compartment; required when `x` has several).

- model:

  With a
  [`fit_kinetics()`](https://stable-uv.github.io/cosmet/reference/fit_kinetics.md)
  fit of several models, the model to integrate.

## Value

A data frame with one row per treatment (or mesocosm) and window:
`treatment`, `concentration`, `mesocosm` (with `by = "mesocosm"`),
`method`, `start`, `end`, `window`, `twa` (in `unit`), `twa_pct_nominal`
(100 `twa` / `concentration`; `NA` when the nominal concentration is
unknown or zero), `n_samples` (sampling occasions with a value in the
window), `n_missing` (samples without a value in the window), `unit`,
`status` (`"ok"`, `"extrapolated"` or `"not_estimable"`) and `reason`.

## Details

The TWA over the window \\\[a, b\]\\, with \\b = a + w\\, is \$\$TWA =
\frac{1}{b - a} \int_a^b C(t)\\ dt.\$\$

With `method = "trapezoid"`, \\C(t)\\ is the linear interpolation
between consecutive samples of the same application period. With
`by = "treatment"`, each sample is the mean of the mesocosms of the
treatment with a value; a missing value is not replaced, and the
interpolation passes over a sample without any value. The profile jumps
at each application: the sample taken before it closes a period and the
one taken after it opens the next. A window that needs the concentration
where there are no samples to interpolate between (before the first
sample, after the last one, or right before or after an application
without a sample there) is not estimable.

With `method = "model"`, \\C(t) = C\_{0,p} e^{-k (t - t_p)}\\ in each
period, integrated exactly: \$\$\int_u^v C(t)\\ dt = \frac{C\_{0,p}}{k}
\left(e^{-k (u - t_p)} - e^{-k (v - t_p)}\right).\$\$ Windows that end
after the last measured value use the curve beyond the data and are
marked `"extrapolated"`. With a
[`fit_kinetics()`](https://stable-uv.github.io/cosmet/reference/fit_kinetics.md)
fit, the curves of the chosen model are integrated numerically
([`stats::integrate()`](https://rdrr.io/r/stats/integrate.html)), period
by period; for a metabolite of an SFO-SFO fit, its curve, so that its
TWA uses the same windows as that of the applied substance.

When the concentration declines exponentially, the straight line between
two samples lies above the curve, so the trapezoidal rule tends to give
larger TWAs than the model, more so the farther apart the samples are.

`twa_pct_nominal` refers the TWA to the nominal concentration of the
treatment (`concentration_col` of
[`meso_exposure()`](https://stable-uv.github.io/cosmet/reference/meso_exposure.md)),
whatever the number of applications. Controls are left out.

## References

Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
fungicide azoxystrobin in two habitats representative of Mediterranean
coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267,
106828.
[doi:10.1016/j.aquatox.2023.106828](https://doi.org/10.1016/j.aquatox.2023.106828)

## See also

[`meso_exposure()`](https://stable-uv.github.io/cosmet/reference/meso_exposure.md),
[`fit_dissipation()`](https://stable-uv.github.io/cosmet/reference/fit_dissipation.md).

## Examples

``` r
expo <- subset(azoxy_exposure, habitat == "eutrophic_lake")
e <- meso_exposure(expo, control = "0", applications = c(0, 14),
                   mesocosm_col = "mesocosm", time_col = "day",
                   treatment_col = "concentration",
                   concentration_col = "concentration",
                   value_col = "azoxystrobin", timing_col = "timing",
                   unit = "µg/L")
calc_twa(e, windows = c(7, 14, 21, 56))
#>    treatment concentration    method start end window        twa
#> 1          2             2 trapezoid     0   7      7   1.674281
#> 2          2             2 trapezoid     0  14     14   1.400198
#> 3          2             2 trapezoid     0  21     21   1.645078
#> 4          2             2 trapezoid     0  56     56   1.295334
#> 5         20            20 trapezoid     0   7      7  16.020235
#> 6         20            20 trapezoid     0  14     14  12.699558
#> 7         20            20 trapezoid     0  21     21  14.212555
#> 8         20            20 trapezoid     0  56     56  10.456149
#> 9        200           200 trapezoid     0   7      7 158.180481
#> 10       200           200 trapezoid     0  14     14 127.552992
#> 11       200           200 trapezoid     0  21     21 145.265605
#> 12       200           200 trapezoid     0  56     56 102.312510
#>    twa_pct_nominal n_samples n_missing unit status reason
#> 1         83.71404         2         0 µg/L     ok   <NA>
#> 2         70.00992         3         0 µg/L     ok   <NA>
#> 3         82.25390         5         0 µg/L     ok   <NA>
#> 4         64.76670         6         0 µg/L     ok   <NA>
#> 5         80.10117         2         0 µg/L     ok   <NA>
#> 6         63.49779         3         0 µg/L     ok   <NA>
#> 7         71.06277         5         0 µg/L     ok   <NA>
#> 8         52.28075         6         0 µg/L     ok   <NA>
#> 9         79.09024         2         0 µg/L     ok   <NA>
#> 10        63.77650         3         0 µg/L     ok   <NA>
#> 11        72.63280         5         0 µg/L     ok   <NA>
#> 12        51.15626         6         0 µg/L     ok   <NA>
calc_twa(e, windows = c(7, 14, 21, 56), method = "model",
         fit = fit_dissipation(e))
#>    treatment concentration method start end window        twa twa_pct_nominal
#> 1          2             2  model     0   7      7   1.641576        82.07881
#> 2          2             2  model     0  14     14   1.366948        68.34740
#> 3          2             2  model     0  21     21   1.612059        80.60296
#> 4          2             2  model     0  56     56   1.225539        61.27694
#> 5         20            20  model     0   7      7  15.560457        77.80228
#> 6         20            20  model     0  14     14  12.383336        61.91668
#> 7         20            20  model     0  21     21  13.911325        69.55662
#> 8         20            20  model     0  56     56   9.098205        45.49103
#> 9        200           200  model     0   7      7 152.951372        76.47569
#> 10       200           200  model     0  14     14 121.259350        60.62967
#> 11       200           200  model     0  21     21 139.451953        69.72598
#> 12       200           200  model     0  56     56  88.254152        44.12708
#>    n_samples n_missing unit status reason
#> 1          2         0 µg/L     ok   <NA>
#> 2          3         0 µg/L     ok   <NA>
#> 3          5         0 µg/L     ok   <NA>
#> 4          6         0 µg/L     ok   <NA>
#> 5          2         0 µg/L     ok   <NA>
#> 6          3         0 µg/L     ok   <NA>
#> 7          5         0 µg/L     ok   <NA>
#> 8          6         0 µg/L     ok   <NA>
#> 9          2         0 µg/L     ok   <NA>
#> 10         3         0 µg/L     ok   <NA>
#> 11         5         0 µg/L     ok   <NA>
#> 12         6         0 µg/L     ok   <NA>
```
