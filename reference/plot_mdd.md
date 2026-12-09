# Plot the minimum detectable differences

`plot_mdd()` draws the MDD classes of
[`calc_mdd()`](https://stable-uv.github.io/cosmet/reference/calc_mdd.md)
for one concentration as a grid of taxa by sampling times, labelled with
the MDD as % of the control. The classes are coloured on `palette`,
darker for smaller MDDs; class 0 is light grey. Needs the optional
packages 'ggplot2' and 'viridisLite'.

## Usage

``` r
plot_mdd(
  x,
  concentration = NULL,
  xlab = "Time",
  palette = getOption("cosmet.palette", "viridis")
)
```

## Arguments

- x:

  A data frame from
  [`calc_mdd()`](https://stable-uv.github.io/cosmet/reference/calc_mdd.md).

- concentration:

  The concentration to show; `NULL` (default) for the highest.

- xlab:

  Label of the time axis (default `"Time"`).

- palette:

  Colour map, as in
  [`plot_prc()`](https://stable-uv.github.io/cosmet/reference/plot_prc.md).

## Value

A ggplot object.

## Examples

``` r
macro <- subset(azoxy, community == "macroinvertebrates" & habitat == "eutrophic_lake")
d <- meso_data(macro, control = "0", zero_fill = FALSE, mesocosm_col = "tank",
               time_col = "day", treatment_col = "concentration",
               concentration_col = "concentration", value_col = "abundance")
mdd <- calc_mdd(test_control(transform_response(d, A = 2), method = "dunnett"))
plot_mdd(mdd, xlab = "Day")
```
