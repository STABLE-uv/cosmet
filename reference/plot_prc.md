# Plot principal response curves

`plot_prc()` draws the PRC of
[`fit_prc()`](https://stable-uv.github.io/cosmet/reference/fit_prc.md):
the coefficient \\c\_{dt}\\ of every treatment over time, and, in a
panel on its right, the weights \\b_k\\ of the taxa with the largest
absolute weights. The names of the taxa are moved up or down so that
they do not overlap, each with a line to its weight, in a column as wide
as the longest name, which a theme added to the plot does not narrow.
The column is measured when the plot is drawn, with the fonts of the
device and the font family, face and size that the names get then, so
that names in another font (for example one set with
[`ggplot2::update_geom_defaults()`](https://ggplot2.tidyverse.org/reference/update_defaults.html)
for the labels of 'ggrepel') are not cut either. Needs the optional
packages 'ggplot2', 'ggrepel', 'patchwork' and 'viridisLite'.

## Usage

``` r
plot_prc(
  x,
  min_weight = 0.25,
  weight_scale = "pseudo_log",
  sigma = 0.35,
  colours = NULL,
  labels = NULL,
  xlab = "Time",
  label_size = 3,
  palette = getOption("cosmet.palette", "viridis")
)
```

## Arguments

- x:

  A `meso_prc` object.

- min_weight:

  Taxa with an absolute weight of at least this value are labelled
  (default 0.25).

- weight_scale:

  `"pseudo_log"` (default) spaces the weights with \\\mathrm{asinh}(b_k
  / \sigma)\\, which keeps a few large weights from squeezing the
  others; `"linear"` uses the weights as they are. The axis is labelled
  with the weights in both cases.

- sigma:

  Scale of the pseudo-logarithm (default 0.35); smaller values compress
  more.

- colours, labels:

  `NULL` (defaults: the control in grey and the treatments on `palette`,
  from light to dark as the concentration increases; labels with the
  concentrations) or one colour or label per treatment, control first,
  optionally named by treatment.

- xlab:

  Label of the time axis (default `"Time"`).

- label_size:

  Size of the taxon labels (default 3).

- palette:

  Colour map, one of those of 'viridisLite': `"viridis"`, `"magma"`,
  `"inferno"`, `"plasma"`, `"cividis"`, `"rocket"` or `"mako"`. The
  default is the option `cosmet.palette` or, if it is not set,
  `"viridis"`.

## Value

A 'patchwork' object (print it to draw it).

## See also

[`fit_prc()`](https://stable-uv.github.io/cosmet/reference/fit_prc.md).

## Examples

``` r
macro <- subset(azoxy, community == "macroinvertebrates" & habitat == "eutrophic_lake")
d <- meso_data(macro, control = "0", zero_fill = FALSE, mesocosm_col = "tank",
               time_col = "day", treatment_col = "concentration",
               concentration_col = "concentration", value_col = "abundance",
               concentration_unit = "µg/L")
prc <- fit_prc(transform_response(d, A = 2))
plot_prc(prc, xlab = "Day")
```
