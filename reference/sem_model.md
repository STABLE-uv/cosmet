# Paths of a structural equation model

`sem_model()` writes the paths of a structural equation model (SEM) of
the variables of
[`sem_data()`](https://stable-uv.github.io/cosmet/reference/sem_data.md):
regressions (directed paths, `from` causes `to`) and residual
covariances. It offers the saturated model of Amador et al. (2024), a
model whose paths among the groups follow the food web (at the same time
or with a delay), and models written path by path.

## Usage

``` r
sem_model(
  data,
  structure,
  links = NULL,
  direction = NULL,
  lag = 0,
  autoregressive = NULL,
  direct = NULL,
  paths = NULL,
  exogenous = NULL,
  responses = NULL
)
```

## Arguments

- data:

  The result of
  [`sem_data()`](https://stable-uv.github.io/cosmet/reference/sem_data.md).

- structure:

  No default:

  - `"saturated"`: every exogenous variable (stressors, their products
    and covariates) affects every response, and all the responses covary
    (0 degrees of freedom). This is the starting point of Amador et al.
    (2024), who then removed the paths that were not significant (see
    [`prune_sem()`](https://stable-uv.github.io/cosmet/reference/prune_sem.md)).

  - `"foodweb"`: the exogenous variables affect the responses (all of
    them, or those of `direct`), and the groups affect each other along
    the links given in `links`, in the `direction` given and with the
    `lag` given. No residual covariance unless given in `paths`: the
    model can be tested.

  - `"none"`: only the paths of `paths`.

- links:

  With `structure = "foodweb"`: a data frame with the trophic links
  between groups, with the columns `resource_group` and `consumer_group`
  (as
  [`group_links()`](https://stable-uv.github.io/cosmet/reference/group_links.md)
  gives them; choose the rows first) or `resource` and `consumer`. Links
  within a group are not paths and are dropped.

- direction:

  With `structure = "foodweb"`, no default: `"top_down"` (the abundance
  of a consumer affects that of its resource, as when grazers are
  released from their predators) or `"bottom_up"` (the resource affects
  its consumer).

- lag:

  With `structure = "foodweb"`: 0 (default) for paths between values of
  the same sample, or a positive whole number for paths from the value
  of the cause that many samples earlier (a lag of
  [`sem_data()`](https://stable-uv.github.io/cosmet/reference/sem_data.md),
  such as `phytoplankton_lag1`) to the current value of its effect.

- autoregressive:

  With `lag` above 0, no default: `TRUE` to add the path from the lag of
  each response to its current value (the persistence of a group from
  one sample to the next, without which the delayed paths between groups
  also carry it), or `FALSE`. The lags in the model are responses (the
  stressors can affect them) and their residuals covary, since they were
  measured together in the earlier sample.

- direct:

  With `structure = "foodweb"`: `NULL` (default: every exogenous
  variable affects every response) or a data frame with the columns
  `from` (exogenous variables; the name of a categorical stressor stands
  for its indicators) and `to` (responses): the direct effects of the
  stressors and covariates of the hypothesis.

- paths:

  `NULL` (default) or a data frame of paths to add, with the columns
  `from`, `to` and `type` (`"regression"` or `"covariance"`; without
  `type`, regressions).
  [`amador2024_paths()`](https://stable-uv.github.io/cosmet/reference/amador2024_paths.md)
  gives those of the final model of the article.

- exogenous, responses:

  `NULL` (default: the stressors, their products and the covariates, and
  the responses, of `data`; lags enter when a path uses them) or the
  names of the variables to use.

## Value

An object of class `meso_sem_model`, a list with `paths` (a data frame
with `from`, `to`, `type` and `origin`: `"exogenous"`, `"foodweb"`,
`"autoregressive"`, `"residual"` or `"user"`), `data` (the
[`sem_data()`](https://stable-uv.github.io/cosmet/reference/sem_data.md)
object) and `settings` (structure, direction, lag, exogenous and
response variables, and the degrees of freedom of the model in a
covariance-based fit).

## Details

The regressions must form a directed acyclic graph (no variable can
affect itself through other variables): `sem_model()` reports the
variables of a cycle so that a link can be removed. Covariances join
responses only; the exogenous variables keep the covariances of the
data. A response without any path to it and without residual covariances
is taken as given, as an exogenous variable (`settings$predetermined`),
as lavaan does. The degrees of freedom are those of a covariance-based
fit with fixed exogenous variables (lavaan): the number of variances and
covariances of the responses and of their covariances with the exogenous
variables, minus the number of free parameters (regressions, residual
variances and covariances).

## References

Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
fungicide azoxystrobin in two habitats representative of Mediterranean
coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267,
106828.
[doi:10.1016/j.aquatox.2023.106828](https://doi.org/10.1016/j.aquatox.2023.106828)

## See also

[`fit_sem()`](https://stable-uv.github.io/cosmet/reference/fit_sem.md),
[`group_links()`](https://stable-uv.github.io/cosmet/reference/group_links.md),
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
sem_model(sd, structure = "saturated")
#> <meso_sem_model>
#> Structure: saturated
#> Exogenous: concentration, lake
#> Responses (6): herbivores, detritivores, predators, phytoplankton, microzooplankton, macrozooplankton
#> Paths: 12 regressions (12 exogenous), 15 residual covariances
#> Degrees of freedom (covariance-based fit): 0
# Top-down paths along a few trophic links
links <- data.frame(resource_group = c("phytoplankton", "microzooplankton", "herbivores"),
                    consumer_group = c("macrozooplankton", "macrozooplankton", "predators"))
sem_model(sd, structure = "foodweb", links = links, direction = "top_down")
#> <meso_sem_model>
#> Structure: foodweb (top_down)
#> Exogenous: concentration, lake
#> Responses (6): herbivores, detritivores, predators, phytoplankton, microzooplankton, macrozooplankton
#> Paths: 15 regressions (12 exogenous, 3 foodweb), 0 residual covariances
#> Degrees of freedom (covariance-based fit): 12
# The same links with a delay of one sample, and the stressors only on some groups
sd1 <- sem_data(totals, covariates = lake, lags = list(macrozooplankton = 1,
                                                       predators = 1), A = 1)
sem_model(sd1, structure = "foodweb", links = links, direction = "top_down", lag = 1,
          autoregressive = TRUE,
          direct = data.frame(from = "concentration",
                              to = c("macrozooplankton", "herbivores")))
#> <meso_sem_model>
#> Structure: foodweb (top_down, lag 1, autoregressive)
#> Exogenous: concentration
#> Responses (7): herbivores, predators, phytoplankton, microzooplankton, macrozooplankton, macrozooplankton_lag1, predators_lag1
#> Paths: 7 regressions (2 autoregressive, 2 exogenous, 3 foodweb), 1 residual covariances
#> Degrees of freedom (covariance-based fit): 20
```
