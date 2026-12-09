# Curves of a kinetic fit

[`predict()`](https://rdrr.io/r/stats/predict.html) gives the curves of
a
[`fit_kinetics()`](https://stable-uv.github.io/cosmet/reference/fit_kinetics.md)
or
[`fit_water_sediment()`](https://stable-uv.github.io/cosmet/reference/fit_water_sediment.md)
fit at given times, for plots and integrals.

## Usage

``` r
# S3 method for class 'meso_kinetics'
predict(object, times = NULL, n = 101, model = NULL, ...)

# S3 method for class 'meso_water_sediment'
predict(object, times = NULL, n = 101, ...)
```

## Arguments

- object:

  A `meso_kinetics` or `meso_water_sediment` object.

- times:

  Times at which to compute the curves, on the time scale of the data,
  or `NULL` (default) for `n` times from each application to the next
  one (or to the last sample).

- n:

  Number of times per period with `times = NULL` (default 101).

- model:

  The models whose curves are wanted, or `NULL` (default) for all.

- ...:

  Not used.

## Value

A data frame with one row per group, period, model, substance (or
compartment) and time: the group columns, `period`, `model`,
`substance`, `compartment`, `time`, `elapsed` and `fit`.

## See also

[`fit_kinetics()`](https://stable-uv.github.io/cosmet/reference/fit_kinetics.md),
[`fit_water_sediment()`](https://stable-uv.github.io/cosmet/reference/fit_water_sediment.md),
[`plot_kinetics()`](https://stable-uv.github.io/cosmet/reference/plot_kinetics.md).
