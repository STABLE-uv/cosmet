# Plot kinetic fits

`plot_kinetics()` draws the values of a kinetic fit with its fitted
curves (the visual assessment that FOCUS asks for besides the chi-square
error), or its residuals: the parent models of
[`fit_kinetics()`](https://stable-uv.github.io/cosmet/reference/fit_kinetics.md)
in one panel per treatment (or mesocosm) and period, the SFO-SFO fit
with a panel per substance, the water-sediment model of
[`fit_water_sediment()`](https://stable-uv.github.io/cosmet/reference/fit_water_sediment.md)
with the water, the sediment and the whole system, and an mkin fit
brought back by
[`from_mkin()`](https://stable-uv.github.io/cosmet/reference/to_mkin.md)
with a panel per variable. Needs the optional packages 'ggplot2' and
'viridisLite'.

## Usage

``` r
plot_kinetics(
  x,
  show = "fit",
  models = NULL,
  scale = "linear",
  xlab = "Time",
  ylab = NULL,
  palette = getOption("cosmet.palette", "viridis")
)
```

## Arguments

- x:

  A `meso_kinetics`, `meso_water_sediment` or `meso_mkin` object.

- show:

  `"fit"` (default): values and fitted curves; `"residuals"`: residuals
  (value minus fitted) against time.

- models:

  With a
  [`fit_kinetics()`](https://stable-uv.github.io/cosmet/reference/fit_kinetics.md)
  fit, the models to draw, or `NULL` (default) for all.

- scale:

  `"linear"` (default) or `"log"` (logarithmic axis of the values; the
  zeros are not drawn).

- xlab, ylab:

  Labels of the axes (defaults: `"Time"`, and the unit of the values).

- palette:

  Colour map, as in
  [`plot_prc()`](https://stable-uv.github.io/cosmet/reference/plot_prc.md).

## Value

A ggplot object.

## Details

Each value is a point; values substituted for a limit by
[`meso_exposure()`](https://stable-uv.github.io/cosmet/reference/meso_exposure.md)
are open circles, and censored values are drawn at their upper limit as
open triangles pointing down. The colours tell apart the models, or the
compartments.

## References

FOCUS (2014). *Generic guidance for estimating persistence and
degradation kinetics from environmental fate studies on pesticides in EU
registration*, version 1.1 (18 December 2014), section 6.3.1.1.

## See also

[`fit_kinetics()`](https://stable-uv.github.io/cosmet/reference/fit_kinetics.md),
[`fit_water_sediment()`](https://stable-uv.github.io/cosmet/reference/fit_water_sediment.md),
[`from_mkin()`](https://stable-uv.github.io/cosmet/reference/to_mkin.md),
[`plot_mass_balance()`](https://stable-uv.github.io/cosmet/reference/plot_mass_balance.md).

## Examples

``` r
ws <- meso_exposure(subset(water_sediment, system == "pond"), control = NULL,
                    applications = 0, mesocosm_col = NULL, time_col = "day",
                    treatment_col = NULL, substance_col = "substance",
                    compartment_col = "compartment", parent = "parent",
                    unit = "% applied", limit_col = "limit", lod_col = "lod",
                    loq_col = "loq", below_limit = "focus")
k <- fit_kinetics(ws, models = c("SFO", "FOMC", "DFOP"),
                  compartment = c("water", "sediment"))
plot_kinetics(k, xlab = "Day")

plot_kinetics(k, show = "residuals", xlab = "Day")

plot_kinetics(fit_water_sediment(ws), xlab = "Day")
```
