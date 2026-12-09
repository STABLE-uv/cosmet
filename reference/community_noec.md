# Community NOECs

`community_noec()` derives one NOEC per sampling time for the whole
community: for every time, a principal component analysis of the samples
of that time, and Williams' test (or Dunnett's) on the scores of its
first axis, as in Amador et al. (2024).

## Usage

``` r
community_noec(
  x,
  method = "williams",
  pre_times = NULL,
  taxa = NULL,
  alpha = 0.05,
  step_variance = "all",
  n_sim = 99999,
  seed = 123
)
```

## Arguments

- x:

  A
  [`meso_data()`](https://stable-uv.github.io/cosmet/reference/meso_data.md)
  object, usually after
  [`transform_response()`](https://stable-uv.github.io/cosmet/reference/transform_response.md).

- method:

  `"williams"` (default, as Amador et al. 2024) or `"dunnett"`.

- pre_times:

  `NULL` or the sampling times before the application (see
  [`derive_noec()`](https://stable-uv.github.io/cosmet/reference/derive_noec.md)).

- taxa:

  `NULL` (default, all) or the taxa to include.

- alpha, step_variance, n_sim, seed:

  As in
  [`test_control()`](https://stable-uv.github.io/cosmet/reference/test_control.md).

## Value

An object of class `meso_noec` (see
[`derive_noec()`](https://stable-uv.github.io/cosmet/reference/derive_noec.md))
with the taxon `"PC1"`, plus `pca`, a data frame with one row per time:
`time`, `n`, `pc1_pct` (% of the variance of that time on the first
axis) and `status`. Both directions are tested, because the sign of a
principal component is arbitrary.

## Missing values and zeros

As in
[`fit_prc()`](https://stable-uv.github.io/cosmet/reference/fit_prc.md),
the table must be complete.

## References

Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
fungicide azoxystrobin in two habitats representative of Mediterranean
coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267,
106828.
[doi:10.1016/j.aquatox.2023.106828](https://doi.org/10.1016/j.aquatox.2023.106828)

## See also

[`derive_noec()`](https://stable-uv.github.io/cosmet/reference/derive_noec.md),
[`fit_prc()`](https://stable-uv.github.io/cosmet/reference/fit_prc.md).

## Examples

``` r
macro <- subset(azoxy, community == "macroinvertebrates" & habitat == "eutrophic_lake")
d <- meso_data(macro, control = "0", zero_fill = FALSE, mesocosm_col = "tank",
               time_col = "day", treatment_col = "concentration",
               concentration_col = "concentration", value_col = "abundance")
cn <- community_noec(transform_response(d, A = 2), pre_times = -7, n_sim = 9999)
noec_table(cn)
#>   taxon -7    7 21 35 56
#> 1   PC1 20 >200 20 20  2
cn$pca
#>   time  n  pc1_pct status
#> 1   -7 12 28.61388     ok
#> 2    7 12 31.32207     ok
#> 3   21 12 30.61154     ok
#> 4   35 12 30.01399     ok
#> 5   56 12 34.85277     ok
```
