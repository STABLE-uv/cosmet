# Compare structural equation models

`compare_sem()` puts the measures of fit of several models of the same
variables and samples side by side, with their differences in AIC and
Akaike weights: for example a model with top-down paths against one with
bottom-up paths, or a hypothesis against its reversed causality.

## Usage

``` r
compare_sem(...)
```

## Arguments

- ...:

  [`fit_sem()`](https://stable-uv.github.io/cosmet/reference/fit_sem.md)
  results of one group each, named (the names are those of the models)
  or not, or a single list of them. They must have the same engine, the
  same treatment of repeated samples, the same variables with the same
  families and the same rows.

## Value

A data frame with one row per model: `model`, `engine`, `n`, the
measures of fit of the engine (see
[`fit_sem()`](https://stable-uv.github.io/cosmet/reference/fit_sem.md)),
`delta_aic` (AIC minus the smallest AIC) and `weight` (the Akaike
weight, \\\exp(-\Delta/2)\\ divided by its sum).

## Details

AIC compares models fitted to the same data: with lavaan, the likelihood
of the variables of the model; with piecewiseSEM, the AIC of Shipley and
Douma (2020). Models with different variables are not comparable. A
difference in AIC below about 2 does not favour either model (Burnham
and Anderson 2002), and the weights are relative to the models compared.

## References

Burnham KP, Anderson DR (2002). *Model Selection and Multimodel
Inference: A Practical Information-Theoretic Approach*, 2nd edition.
Springer, New York. [doi:10.1007/b97636](https://doi.org/10.1007/b97636)

Shipley B, Douma JC (2020). Generalized AIC and chi-squared statistics
for path models consistent with directed acyclic graphs. *Ecology*
101(3), e02960. [doi:10.1002/ecy.2960](https://doi.org/10.1002/ecy.2960)

## See also

[`fit_sem()`](https://stable-uv.github.io/cosmet/reference/fit_sem.md),
[`sem_model()`](https://stable-uv.github.io/cosmet/reference/sem_model.md).

## Examples

``` r
communities <- lapply(c(phytoplankton = "phytoplankton", zooplankton = "zooplankton",
                        macroinvertebrates = "macroinvertebrates"), function(cm) {
  meso_data(subset(azoxy, community == cm), mesocosm_col = "tank", time_col = "day",
            treatment_col = "concentration", concentration_col = "concentration",
            value_col = "abundance", control = "0", zero_fill = FALSE)
})
totals <- group_totals(communities, amador2024_groups, measure = "abundance")
sd <- sem_data(totals, times = 7, A = 1)
links <- data.frame(resource_group = c("phytoplankton", "herbivores"),
                    consumer_group = c("macrozooplankton", "predators"))
top <- fit_sem(sem_model(sd, structure = "foodweb", links = links, direction = "top_down"),
               engine = "lavaan")
bottom <- fit_sem(sem_model(sd, structure = "foodweb", links = links,
                            direction = "bottom_up"), engine = "lavaan")
compare_sem(top_down = top, bottom_up = bottom)
#>       model engine  n    chisq df   p_value       cfi      tli      rmsea
#> 1  top_down lavaan 24 15.31014 13 0.2883935 0.9610638 0.937103 0.08604821
#> 2 bottom_up lavaan 24 15.31014 13 0.2883935 0.9610638 0.937103 0.08604821
#>        srmr      aic      bic delta_aic weight
#> 1 0.1084101 365.5045 381.9972         0    0.5
#> 2 0.1084101 365.5045 381.9972         0    0.5
```
