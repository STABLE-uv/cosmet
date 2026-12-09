# Paths of the final structural equation model of Amador et al. (2024)

`amador2024_paths()` gives the paths of the final model of the article:
the regressions kept after removing those that were not significant from
the saturated model, and the residual covariances of the model that was
fitted. Use them with
[`sem_model()`](https://stable-uv.github.io/cosmet/reference/sem_model.md)
(`structure = "none"`) and
[`fit_sem()`](https://stable-uv.github.io/cosmet/reference/fit_sem.md)
(`engine = "lavaan"`) to reproduce it.

## Usage

``` r
amador2024_paths(exposure = "concentration", habitat = "lake")
```

## Arguments

- exposure:

  Name of the exposure variable (default `"concentration"`, the nominal
  concentration in µg/L, in linear scale as in the article).

- habitat:

  Name of the habitat variable (default `"lake"`: 1 for the eutrophic
  lake, 0 for the water spring).

## Value

A data frame with the columns `from`, `to` and `type`: 9 regressions
(macrozooplankton, detritivores, decomposition and periphyton on the
exposure and the habitat, and herbivores on the exposure) and 26
residual covariances. The variables are the groups of
[amador2024_groups](https://stable-uv.github.io/cosmet/reference/amador2024_groups.md)
and the endpoints of
[azoxy_functions](https://stable-uv.github.io/cosmet/reference/azoxy_functions.md).

## Details

The model was reconstructed from the script and the table of the
analysis of the article: with the counts of
[azoxy](https://stable-uv.github.io/cosmet/reference/azoxy.md) and the
endpoints of
[azoxy_functions](https://stable-uv.github.io/cosmet/reference/azoxy_functions.md)
on days 7 and 21, transformed with \\\ln(x + 1)\\, it gives \\\chi^2\\ =
27.44 with 19 degrees of freedom (27.43 with the unrounded counts of the
article), p = 0.095, and the standardized coefficients of its Figure 7.
The script wrote 20 covariances; lavaan added by default those among the
variables with a regression (6 more), which are written here. The final
model kept the regression of periphyton on the exposure (p = 0.051 in
the saturated model) and left out that of microzooplankton (p = 0.030),
so
[`prune_sem()`](https://stable-uv.github.io/cosmet/reference/prune_sem.md)
does not give it.

## References

Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
fungicide azoxystrobin in two habitats representative of Mediterranean
coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267,
106828.
[doi:10.1016/j.aquatox.2023.106828](https://doi.org/10.1016/j.aquatox.2023.106828)

## See also

[`sem_model()`](https://stable-uv.github.io/cosmet/reference/sem_model.md),
[`fit_sem()`](https://stable-uv.github.io/cosmet/reference/fit_sem.md).

## Examples

``` r
p <- amador2024_paths()
table(p$type)
#> 
#> covariance regression 
#>         26          9 
p[p$type == "regression", ]
#>            from               to       type
#> 1 concentration macrozooplankton regression
#> 2          lake macrozooplankton regression
#> 3 concentration       herbivores regression
#> 4 concentration     detritivores regression
#> 5          lake     detritivores regression
#> 6 concentration    decomposition regression
#> 7          lake    decomposition regression
#> 8 concentration       periphyton regression
#> 9          lake       periphyton regression
```
