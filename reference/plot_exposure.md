# Plot the measured exposure

`plot_exposure()` draws the concentrations of a
[`meso_exposure()`](https://stable-uv.github.io/cosmet/reference/meso_exposure.md)
object over time, one panel per treatment, with the applications of the
treatment as dashed lines, its nominal concentration as a dotted line
and, optionally, the curves of
[`fit_dissipation()`](https://stable-uv.github.io/cosmet/reference/fit_dissipation.md).
Needs the optional packages 'ggplot2' and 'viridisLite'.

## Usage

``` r
plot_exposure(
  x,
  fit = NULL,
  show = "mean_sd",
  scale = "linear",
  show_control = FALSE,
  show_nominal = TRUE,
  colours = NULL,
  labels = NULL,
  xlab = "Time",
  palette = getOption("cosmet.palette", "viridis"),
  substance = NULL,
  compartment = NULL
)
```

## Arguments

- x:

  A `meso_exposure` object.

- fit:

  `NULL` (default) or the result of `fit_dissipation(x)`, whose curves
  are drawn. Without it, lines join the samples of each application
  period, the profile that
  [`calc_twa()`](https://stable-uv.github.io/cosmet/reference/calc_twa.md)
  integrates.

- show:

  `"mean_sd"` (default): mean and standard deviation of the mesocosms of
  each treatment; `"replicates"`: the value of each mesocosm; `"both"`.

- scale:

  `"linear"` (default; the y axis starts at zero) or `"log"`
  (logarithmic y axis; zeros are not drawn, and an error bar whose lower
  end would not be positive is drawn from the mean up).

- show_control:

  Draw the panel of the controls too (default `FALSE`); it is empty when
  the controls have no values.

- show_nominal:

  Draw the nominal concentration of each treatment (`concentration_col`
  of
  [`meso_exposure()`](https://stable-uv.github.io/cosmet/reference/meso_exposure.md))
  as a dotted line (default `TRUE`; nothing is drawn when it is
  unknown).

- colours, labels:

  `NULL` (defaults: the treatments on `palette`, from light to dark as
  the concentration increases, and the control in grey; labels with the
  concentrations) or one colour or label per treatment, control first,
  optionally named by treatment.

- xlab:

  Label of the time axis (default `"Time"`).

- palette:

  Colour map, as in
  [`plot_prc()`](https://stable-uv.github.io/cosmet/reference/plot_prc.md).

- substance, compartment:

  The substance and the compartment of `x` to use (defaults: the applied
  substance, and the only compartment; required when `x` has several).

## Value

A 'ggplot2' object.

## See also

[`meso_exposure()`](https://stable-uv.github.io/cosmet/reference/meso_exposure.md),
[`fit_dissipation()`](https://stable-uv.github.io/cosmet/reference/fit_dissipation.md),
[`calc_twa()`](https://stable-uv.github.io/cosmet/reference/calc_twa.md).

## Examples

``` r
expo <- subset(azoxy_exposure, habitat == "eutrophic_lake")
e <- meso_exposure(expo, control = "0", applications = c(0, 14),
                   mesocosm_col = "mesocosm", time_col = "day",
                   treatment_col = "concentration",
                   concentration_col = "concentration",
                   value_col = "azoxystrobin", timing_col = "timing",
                   unit = "µg/L")
plot_exposure(e, fit = fit_dissipation(e), xlab = "Day")

plot_exposure(e, show = "replicates", scale = "log", xlab = "Day")
```
