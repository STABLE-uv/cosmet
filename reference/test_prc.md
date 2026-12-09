# Test the principal response curves

`test_prc()` tests whether the first PRC axis explains more of the
treatment effect than expected by chance, by permuting the complete time
series of the mesocosms among treatments, and, for every sampling time,
whether the treatments differ (redundancy analysis of that time).

## Usage

``` r
test_prc(x, n_perm = 999, by_time = TRUE, seed = 123)
```

## Arguments

- x:

  A `meso_prc` object from
  [`fit_prc()`](https://stable-uv.github.io/cosmet/reference/fit_prc.md).

- n_perm:

  Number of permutations (default 999).

- by_time:

  If `TRUE` (default), also test every sampling time.

- seed:

  Seed of the permutations (default 123). With a number, the result is
  reproducible and the global random number stream is restored
  afterwards; with `NULL`, the current stream is used.

## Value

An object of class `meso_prc_test`, a list with `global` (one row: `df`,
`variance` of the first axis, `F`, `p_value`, `n_perm`), `by_time` (one
row per time: `time`, `n`, `r_squared`, `adj_r_squared`, `F`, `p_value`,
`n_perm`; `NULL` with `by_time = FALSE`) and `settings`.

## Details

Global test: F statistic of the first constrained axis of the PRC model
([`vegan::anova.cca()`](https://vegandevs.github.io/vegan/reference/anova.cca.html)
with `first = TRUE`), with the mesocosms as whole plots permuted freely
and no permutation within them, so that each time series stays intact.
Tests by time: RDA of the samples of that time on the treatment, with
free permutations.

## Assumptions

The global test needs every mesocosm to be sampled at every time; an
unbalanced design is an error.

## Reproducibility

p-values have a Monte Carlo error of about \\\sqrt{p (1 - p) /
n\_{perm}}\\. The same seed can give different permutations in other
versions of R or 'permute'.

## References

van den Brink PJ, ter Braak CJF (1999). Principal response curves:
analysis of time-dependent multivariate responses of biological
community to stress. *Environmental Toxicology and Chemistry* 18,
138–148.
[doi:10.1002/etc.5620180207](https://doi.org/10.1002/etc.5620180207)

## Examples

``` r
macro <- subset(azoxy, community == "macroinvertebrates" & habitat == "eutrophic_lake")
d <- meso_data(macro, control = "0", zero_fill = FALSE, mesocosm_col = "tank",
               time_col = "day", treatment_col = "concentration",
               concentration_col = "concentration", value_col = "abundance")
prc <- fit_prc(transform_response(d, A = 2))
test_prc(prc, n_perm = 199)
#> <meso_prc_test>
#> First PRC axis: F = 8.473, p = 0.005 (199 permutations of whole time series)
#> Tests by time (RDA on treatment):
#>  time  n r_squared adj_r_squared    F p_value n_perm
#>    -7 12     0.346        0.1006 1.41   0.110    199
#>     7 12     0.306        0.0455 1.17   0.245    199
#>    21 12     0.363        0.1246 1.52   0.090    199
#>    35 12     0.455        0.2508 2.23   0.005    199
#>    56 12     0.425        0.2090 1.97   0.005    199
```
