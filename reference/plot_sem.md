# Path diagram of a structural equation model

`plot_sem()` draws the variables of a structural equation model and its
paths: regressions as arrows, coloured by the sign of their standardized
coefficient and labelled with it, and residual covariances as dashed
grey arcs, in the style of Figure 7 of Amador et al. (2024). Before
fitting, it draws the hypothesised paths of a model.

## Usage

``` r
plot_sem(
  x,
  layout = NULL,
  show = "significant",
  covariances = TRUE,
  labels = NULL,
  r2 = TRUE,
  colours = c("#0072B2", "#D55E00"),
  digits = 2
)
```

## Arguments

- x:

  A
  [`fit_sem()`](https://stable-uv.github.io/cosmet/reference/fit_sem.md)
  result, or a
  [`sem_model()`](https://stable-uv.github.io/cosmet/reference/sem_model.md)
  (paths without coefficients).

- layout:

  `NULL` (default) or a data frame with the columns `variable`, `x` and
  `y`, the position of each variable. By default the groups (from
  [`group_totals()`](https://stable-uv.github.io/cosmet/reference/group_totals.md))
  go in the top row, their lags below them, the stressors, their
  products and the covariates in the middle and the other responses
  (such as functional endpoints) at the bottom.

- show:

  `"significant"` (default: only the paths with p \< `alpha` of the fit,
  as in the article) or `"all"` (the others dashed and grey).

- covariances:

  `TRUE` (default) to draw the residual covariances (those that `show`
  keeps).

- labels:

  `NULL` or a named character vector of labels for the variables (for
  example `c(lake = "Eutrophic lake")`). By default the names of the
  variables, with indicators as `temperature: heatwave`, products with a
  multiplication sign and lags as `phytoplankton (lag 1)`.

- r2:

  `TRUE` (default) to write the R² of each response under its name.

- colours:

  Two colours, for positive and negative coefficients (default blue and
  vermillion of the Okabe-Ito palette).

- digits:

  Digits of the coefficients (default 2).

## Value

A ggplot object.

## Details

Asterisks mark p \< 0.05 (`*`) and p \< 0.01 (`**`). The sign is in the
label as well as in the colour. Paths between variables of the same row
are drawn as arcs above the top row or below the bottom row.

## References

Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
fungicide azoxystrobin in two habitats representative of Mediterranean
coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267,
106828.
[doi:10.1016/j.aquatox.2023.106828](https://doi.org/10.1016/j.aquatox.2023.106828)

## See also

[`fit_sem()`](https://stable-uv.github.io/cosmet/reference/fit_sem.md).

## Examples

``` r
communities <- lapply(c(phytoplankton = "phytoplankton", zooplankton = "zooplankton",
                        macroinvertebrates = "macroinvertebrates"), function(cm) {
  meso_data(subset(azoxy, community == cm), mesocosm_col = "tank", time_col = "day",
            treatment_col = "concentration", concentration_col = "concentration",
            value_col = "abundance", control = "0", zero_fill = FALSE)
})
totals <- group_totals(communities, amador2024_groups, measure = "abundance")
functions <- meso_data(azoxy_functions, mesocosm_col = "tank", time_col = "day",
                       treatment_col = "concentration",
                       concentration_col = "concentration", taxon_col = "endpoint",
                       control = "0", zero_fill = FALSE)
lake <- unique(data.frame(mesocosm = azoxy$tank,
                          lake = as.numeric(azoxy$habitat == "eutrophic_lake")))
sd <- sem_data(list(totals, functions), covariates = lake, times = c(7, 21), A = 1)
fit <- fit_sem(sem_model(sd, structure = "none", paths = amador2024_paths()),
               engine = "lavaan", repeated = "ignore")
plot_sem(fit, labels = c(concentration = "Azoxystrobin", lake = "Eutrophic lake"))
```
