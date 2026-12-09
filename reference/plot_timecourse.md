# Plot taxa over time

`plot_timecourse()` draws, for each taxon, the mean of every treatment
at every sampling time, with the application times as dashed vertical
lines. Needs the optional packages 'ggplot2' and 'viridisLite'.

## Usage

``` r
plot_timecourse(
  x,
  taxa,
  scale = "response",
  show_replicates = FALSE,
  colours = NULL,
  labels = NULL,
  xlab = "Time",
  palette = getOption("cosmet.palette", "viridis")
)
```

## Arguments

- x:

  A
  [`meso_data()`](https://stable-uv.github.io/cosmet/reference/meso_data.md)
  object.

- taxa:

  The taxa (or variables) to plot.

- scale:

  `"response"` (default, the scale of the analyses) or `"value"` (the
  original values).

- show_replicates:

  If `TRUE`, also the value of each mesocosm (default `FALSE`).

- colours, labels, palette:

  As in
  [`plot_prc()`](https://stable-uv.github.io/cosmet/reference/plot_prc.md).

- xlab:

  Label of the time axis (default `"Time"`).

## Value

A ggplot object.

## Missing values and zeros

Means are those of the known values; unknown values are left out of
them.

## Examples

``` r
macro <- subset(azoxy, community == "macroinvertebrates" & habitat == "eutrophic_lake")
d <- meso_data(macro, control = "0", zero_fill = FALSE, mesocosm_col = "tank",
               time_col = "day", treatment_col = "concentration",
               concentration_col = "concentration", value_col = "abundance",
               applications = c(0, 14))
plot_timecourse(transform_response(d, A = 2), taxa = c("Chironomini", "Cloeon"))
```
