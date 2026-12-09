# Remove paths that are not significant

`prune_sem()` removes, one at a time, the regression with the largest
p-value at or above `alpha` and fits the model again, until every
remaining candidate is significant. This is the step from the saturated
model to the final model that Amador et al. (2024) describe.

## Usage

``` r
prune_sem(fit, alpha = 0.05, candidates = "exogenous")
```

## Arguments

- fit:

  A
  [`fit_sem()`](https://stable-uv.github.io/cosmet/reference/fit_sem.md)
  result, usually of a saturated model (`structure = "saturated"` in
  [`sem_model()`](https://stable-uv.github.io/cosmet/reference/sem_model.md)).

- alpha:

  Significance level (default 0.05).

- candidates:

  `"exogenous"` (default: only the regressions from the exposure and the
  covariates, as in the article) or `"all"` (every regression).

## Value

The final
[`fit_sem()`](https://stable-uv.github.io/cosmet/reference/fit_sem.md)
result, with `pruning`: a data frame with one row per removed path
(`step`, `from`, `to`, `p_value` when it was removed). Residual
covariances are kept. With piecewiseSEM, the last regression of a
response is not removed (every response needs one).

## Details

Paths chosen by their p-values in the same data that are then used to
judge the fit make the fit look better than it is: the final model is a
description of these data, not a test of a hypothesis. The final model
of Amador et al. (2024) does not follow this rule exactly (see
[`amador2024_paths()`](https://stable-uv.github.io/cosmet/reference/amador2024_paths.md)).

## See also

[`fit_sem()`](https://stable-uv.github.io/cosmet/reference/fit_sem.md),
[`amador2024_paths()`](https://stable-uv.github.io/cosmet/reference/amador2024_paths.md).

## Examples

``` r
communities <- lapply(c(phytoplankton = "phytoplankton", zooplankton = "zooplankton",
                        macroinvertebrates = "macroinvertebrates"), function(cm) {
  meso_data(subset(azoxy, community == cm), mesocosm_col = "tank", time_col = "day",
            treatment_col = "concentration", concentration_col = "concentration",
            value_col = "abundance", control = "0", zero_fill = FALSE)
})
totals <- group_totals(communities, amador2024_groups, measure = "abundance")
lake <- unique(data.frame(mesocosm = azoxy$tank,
                          lake = as.numeric(azoxy$habitat == "eutrophic_lake")))
sd <- sem_data(totals, covariates = lake, times = c(7, 21), A = 1)
fit <- fit_sem(sem_model(sd, structure = "saturated"), engine = "lavaan",
               repeated = "ignore")
pruned <- prune_sem(fit)
pruned$pruning
#>   step          from               to   p_value
#> 1    1          lake microzooplankton 0.8031447
#> 2    2          lake    phytoplankton 0.6240097
#> 3    3 concentration    phytoplankton 0.5929982
#> 4    4          lake        predators 0.3818039
#> 5    5          lake       herbivores 0.4981979
#> 6    6 concentration        predators 0.3628091
pruned
#> <meso_sem> lavaan, 48 rows (24 mesocosms), repeated samples: ignore
#> Chi-squared = 2.603, df = 6, p = 0.857; CFI = 1.000, RMSEA = 0.000, SRMR = 0.062, GFI = 0.993, AGFI = 0.956
#> Regressions (6), standardized; * p < 0.05:
#>   concentration -> herbivores: -0.39 *
#>   concentration -> detritivores: -0.44 *
#>   lake -> detritivores: -0.72 *
#>   concentration -> microzooplankton: -0.27 *
#>   concentration -> macrozooplankton: -0.60 *
#>   lake -> macrozooplankton: 0.26 *
#> Residual covariances: 15 (3 significant: herbivores ~~ predators 0.63; phytoplankton ~~ macrozooplankton 0.36; microzooplankton ~~ macrozooplankton 0.44)
#> Pruned: 6 regression(s) removed with alpha = 0.05
```
