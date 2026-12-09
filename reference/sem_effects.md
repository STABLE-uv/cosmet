# Direct, indirect and total effects of a structural equation model

`sem_effects()` decomposes the effect of a variable (by default, the
exposure and the covariates) on each response into the direct effect,
the effect along each indirect path and the total indirect and total
effects, with Monte Carlo confidence intervals.

## Usage

``` r
sem_effects(
  fit,
  from = NULL,
  to = NULL,
  n_draws = 10000,
  level = 0.95,
  seed = 1
)
```

## Arguments

- fit:

  A
  [`fit_sem()`](https://stable-uv.github.io/cosmet/reference/fit_sem.md)
  result (of one model, or multigroup: then the effects of each group,
  with a column `group`).

- from:

  `NULL` (default: the exogenous variables of the model) or the names of
  the variables whose effects are wanted.

- to:

  `NULL` (default: every variable that `from` reaches) or the names of
  the responses.

- n_draws:

  Number of Monte Carlo draws (default 10000).

- level:

  Level of the confidence intervals (default 0.95).

- seed:

  Seed of the draws (default 1; `NULL` uses the current random stream).
  The random stream of the session is restored afterwards.

## Value

A data frame with one row per effect, ordered by `from`, `to` and type
of effect, and the columns `from`, `to`, `effect` (`"direct"`, `"path"`
for each indirect path, `"indirect"` for their sum and `"total"`),
`path` (the variables of the path, joined by `" -> "`), `estimate`
(unstandardized: change of `to`, on the scale of the data, for one unit
of `from`), `lower`, `upper`, `scale` (`"data"`, or `"link"` when `to`
has a family other than Gaussian in
[`fit_sem()`](https://stable-uv.github.io/cosmet/reference/fit_sem.md):
the change of its linear predictor, the logarithm or the logit of its
expected value), `std_estimate`, `std_lower`, `std_upper`
(standardized), `level`, `interval` (`"confidence"`), `method`
(`"monte_carlo"`) and `uncertainty` (`"parameter"`).

## Details

With \\B\\ the matrix of the regression coefficients (\\B\_{ij}\\, the
effect of variable \\j\\ on \\i\\), the effect along a path is the
product of its coefficients, the total effects are \\(I - B)^{-1} - I\\
and the indirect effects are the total minus the direct ones (Bollen
1987). The intervals are percentiles of the effects computed from
`n_draws` vectors of coefficients drawn from a multivariate normal
distribution with the estimates and their covariance matrix (Preacher
and Selig 2012): lavaan gives the covariances of all the coefficients;
with piecewiseSEM the coefficients of different regressions are
independent. The standardized effects multiply the effects by \\s_x /
s_y\\, with the standard deviations of the standardized coefficients of
the engine, taken as fixed. The intervals include only the uncertainty
of the coefficients, not that of the choice of the model, of the groups
or of the masses of a biomass.

With responses of other families
([`fit_sem()`](https://stable-uv.github.io/cosmet/reference/fit_sem.md),
`family`), a product of coefficients is an effect only when every
response between `from` and `to` is Gaussian: the expected linear
predictor of `to` is then linear in the expected values of those
responses, and the effect is on the scale of its link
(`scale = "link"`). Paths through a response of another family are
refused: its expected value is not linear in its causes, so the effects
depend on the levels of the variables;
[`sem_scenarios()`](https://stable-uv.github.io/cosmet/reference/sem_scenarios.md)
simulates them.

## References

Bollen KA (1987). Total, direct, and indirect effects in structural
equation models. *Sociological Methodology* 17, 37–69.
[doi:10.2307/271028](https://doi.org/10.2307/271028)

Preacher KJ, Selig JP (2012). Advantages of Monte Carlo confidence
intervals for indirect effects. *Communication Methods and Measures* 6,
77–98.
[doi:10.1080/19312458.2012.679848](https://doi.org/10.1080/19312458.2012.679848)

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
lake <- unique(data.frame(mesocosm = azoxy$tank,
                          lake = as.numeric(azoxy$habitat == "eutrophic_lake")))
sd <- sem_data(totals, covariates = lake, times = c(7, 21), A = 1)
links <- data.frame(resource_group = c("phytoplankton", "microzooplankton"),
                    consumer_group = c("macrozooplankton", "macrozooplankton"))
m <- sem_model(sd, structure = "foodweb", links = links, direction = "top_down")
fit <- fit_sem(m, engine = "lavaan", repeated = "ignore")
e <- sem_effects(fit, from = "concentration", n_draws = 2000)
e[e$to == "phytoplankton", c("effect", "path", "std_estimate", "std_lower", "std_upper")]
#>      effect                                               path std_estimate
#> 9    direct                     concentration -> phytoplankton   0.22720136
#> 10     path concentration -> macrozooplankton -> phytoplankton  -0.30412070
#> 11 indirect                                               <NA>  -0.30412070
#> 12    total                                               <NA>  -0.07691934
#>     std_lower   std_upper
#> 9  -0.1326988  0.60011001
#> 10 -0.5717849 -0.05998257
#> 11 -0.5717849 -0.05998257
#> 12 -0.3594212  0.21800699
```
