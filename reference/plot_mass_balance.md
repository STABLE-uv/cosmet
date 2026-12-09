# Plot the mass balance of a water-sediment study

`plot_mass_balance()` draws, at each sampling time, the mean amounts of
every substance in every compartment of a
[`meso_exposure()`](https://stable-uv.github.io/cosmet/reference/meso_exposure.md)
object as stacked bars, with their sum (the recovery) as a line: the
distribution of the applied substance and its metabolites between the
water and the sediment, and how much of the applied amount is accounted
for. It needs values in a percentage unit (such as the percentage of the
applied radioactivity), the same in all the compartments. Needs the
optional packages 'ggplot2' and 'viridisLite'.

## Usage

``` r
plot_mass_balance(
  x,
  treatment = NULL,
  xlab = "Time",
  palette = getOption("cosmet.palette", "viridis")
)
```

## Arguments

- x:

  A `meso_exposure` object with values in percent.

- treatment:

  The treatment to draw; required when `x` has more than one treated
  treatment.

- xlab:

  Label of the time axis (default `"Time"`).

- palette:

  Colour map, as in
  [`plot_prc()`](https://stable-uv.github.io/cosmet/reference/plot_prc.md).

## Value

A ggplot object.

## Details

Each bar adds up the mean of the replicates of each substance and
compartment at a sampling time (missing, omitted and censored values are
left out of the means). The recovery is the sum of the means; a dashed
line marks 100 %. The bars are drawn at evenly spaced positions,
labelled with the sampling times.

## See also

[`meso_exposure()`](https://stable-uv.github.io/cosmet/reference/meso_exposure.md),
[`fit_water_sediment()`](https://stable-uv.github.io/cosmet/reference/fit_water_sediment.md),
[`plot_kinetics()`](https://stable-uv.github.io/cosmet/reference/plot_kinetics.md).

## Examples

``` r
ws <- meso_exposure(subset(water_sediment, system == "river"), control = NULL,
                    applications = 0, mesocosm_col = NULL, time_col = "day",
                    treatment_col = NULL, substance_col = "substance",
                    compartment_col = "compartment", parent = "parent",
                    unit = "% applied", limit_col = "limit", lod_col = "lod",
                    loq_col = "loq", below_limit = "focus")
plot_mass_balance(ws, xlab = "Day")
```
