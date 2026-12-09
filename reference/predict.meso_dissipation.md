# Fitted dissipation curves

Concentrations predicted by a
[`fit_dissipation()`](https://stable-uv.github.io/cosmet/reference/fit_dissipation.md)
fit, on a grid of times for each period or at the given times.

## Usage

``` r
# S3 method for class 'meso_dissipation'
predict(object, times = NULL, n = 101, ...)
```

## Arguments

- object:

  A `meso_dissipation` object.

- times:

  `NULL` (default), for `n` times from each application to the next one
  (to the last value used, in the last period); or a vector of times at
  which to predict. A time equal to an application time takes the curve
  of that application.

- n:

  Number of times per period when `times` is `NULL` (default 101).

- ...:

  Not used.

## Value

A data frame with `treatment`, `concentration`, `mesocosm` (with
`by = "mesocosm"`), `period`, `time`, `elapsed` (time since the
application) and `fit` (predicted concentration). Periods whose fit is
not available give no rows with `times = NULL` and `NA` otherwise, as do
times before the first application of the treatment.

## See also

[`fit_dissipation()`](https://stable-uv.github.io/cosmet/reference/fit_dissipation.md).

## Examples

``` r
expo <- subset(azoxy_exposure, habitat == "eutrophic_lake")
e <- meso_exposure(expo, control = "0", applications = c(0, 14),
                   mesocosm_col = "mesocosm", time_col = "day",
                   treatment_col = "concentration",
                   concentration_col = "concentration",
                   value_col = "azoxystrobin", timing_col = "timing")
dis <- fit_dissipation(e)
predict(dis, times = c(0, 7, 14, 21, 56))
#>    treatment concentration period time elapsed         fit
#> 1          2             2      1    0       0   1.9985643
#> 2          2             2      1    7       7   1.3298627
#> 3          2             2      2   14       0   2.4040379
#> 4          2             2      2   21       7   1.8268996
#> 5          2             2      2   56      42   0.4630005
#> 6         20            20      1    0       0  19.9995165
#> 7         20            20      1    7       7  11.8325489
#> 8         20            20      2   14       0  20.4165448
#> 9         20            20      2   21       7  13.9303148
#> 10        20            20      2   56      42   2.0599390
#> 11       200           200      1    0       0 197.5084361
#> 12       200           200      1    7       7 115.6596528
#> 13       200           200      2   14       0 216.5783962
#> 14       200           200      2   21       7 140.5568061
#> 15       200           200      2   56      42  16.1821273
```
