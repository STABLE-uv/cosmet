# Plot the NOECs of every taxon and time

`plot_noec()` draws the NOECs of
[`derive_noec()`](https://stable-uv.github.io/cosmet/reference/derive_noec.md)
or
[`community_noec()`](https://stable-uv.github.io/cosmet/reference/community_noec.md)
as a grid of taxa by sampling times. Cells with an effect are coloured
by their NOEC on `palette` (darker for lower concentrations) and
labelled with it, with a triangle for the direction (up for increases,
down for decreases); cells without an effect at the highest
concentration are light grey; cells that could not be tested are blank.
Needs the optional packages 'ggplot2' and 'viridisLite'.

## Usage

``` r
plot_noec(
  x,
  selected = FALSE,
  xlab = "Time",
  palette = getOption("cosmet.palette", "viridis")
)
```

## Arguments

- x:

  A `meso_noec` object.

- selected:

  If `TRUE`, only the selected effects are coloured and labelled, and
  only the taxa with at least one are shown (default `FALSE`).

- xlab:

  Label of the time axis (default `"Time"`).

- palette:

  Colour map, as in
  [`plot_prc()`](https://stable-uv.github.io/cosmet/reference/plot_prc.md).

## Value

A ggplot object.

## See also

[`noec_table()`](https://stable-uv.github.io/cosmet/reference/noec_table.md).

## Examples

``` r
macro <- subset(azoxy, community == "macroinvertebrates" & habitat == "eutrophic_lake")
d <- meso_data(macro, control = "0", zero_fill = FALSE, mesocosm_col = "tank",
               time_col = "day", treatment_col = "concentration",
               concentration_col = "concentration", value_col = "abundance")
noec <- derive_noec(test_control(transform_response(d, A = 2), method = "dunnett"),
                    pre_times = -7)
plot_noec(noec, xlab = "Day")
```
