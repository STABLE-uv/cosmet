# Measured concentrations against the nominal ones

`compare_nominal()` compares, for each application of each treatment,
the concentration measured right after it with the nominal concentration
that the application adds: a check of the dosing and of the build-up of
the substance with repeated applications.

## Usage

``` r
compare_nominal(
  x,
  by = "treatment",
  lag = 0,
  substance = NULL,
  compartment = NULL
)
```

## Arguments

- x:

  A `meso_exposure` object.

- by:

  `"treatment"` (default; mean of the mesocosms of the treatment with a
  value) or `"mesocosm"`.

- lag:

  Longest time between an application and a sample for the sample to
  count as taken right after it (or right before it). The default, 0,
  takes only the samples taken at the application time; with times in
  days, `lag = 1/24` also takes those taken up to one hour later.

- substance, compartment:

  The substance and the compartment of `x` to use (defaults: the applied
  substance, and the only compartment; required when `x` has several).

## Value

A data frame with one row per treatment (or mesocosm) and application:
`treatment`, `concentration`, `mesocosm` (with `by = "mesocosm"`),
`application` (1, 2, ...), `time` (of the application), `nominal`,
`time_before`, `before`, `n_before` (values in the mean), `time_after`,
`after`, `n_after`, `pct_nominal`, `pct_added`, `unit`, `status` and
`reason`. `status` is `"ok"`, `"no_before"` (`pct_added` is `NA`: no
value right before the application) or `"not_estimable"` (no value right
after the application, or a nominal concentration that is unknown or
zero).

## Details

For application \\p\\, with nominal concentration \\N_p\\
(`x$applications$nominal`), mean concentration measured right after it
\\A_p\\ and right before it \\B_p\\: \$\$pct\\nominal = 100 A_p / N_p,
\qquad pct\\added = 100 (A_p - B_p) / N_p.\$\$ After the first
application, `pct_nominal` measures the dosing. After later ones, it
includes what remained of the earlier applications, so it can exceed 100
%; `pct_added` measures the dosing of that application alone, and needs
a sample right before it.

Right after an application means the earliest sampling occasion within
`lag` after it, with at least one value; right before, the latest within
`lag` before it, among the samples of the previous period. Missing
values are left out of the means and never replaced.

## See also

[`meso_exposure()`](https://stable-uv.github.io/cosmet/reference/meso_exposure.md),
[`calc_twa()`](https://stable-uv.github.io/cosmet/reference/calc_twa.md)
(`twa_pct_nominal`),
[`fit_dissipation()`](https://stable-uv.github.io/cosmet/reference/fit_dissipation.md)
(`c0_pct_nominal`).

## Examples

``` r
expo <- subset(azoxy_exposure, habitat == "eutrophic_lake")
e <- meso_exposure(expo, control = "0", applications = c(0, 14),
                   mesocosm_col = "mesocosm", time_col = "day",
                   treatment_col = "concentration",
                   concentration_col = "concentration",
                   value_col = "azoxystrobin", timing_col = "timing",
                   unit = "µg/L")
compare_nominal(e)[c("treatment", "application", "after", "pct_nominal",
                     "pct_added", "status")]
#>   treatment application      after pct_nominal pct_added    status
#> 1         2           1   1.965941    98.29703        NA no_before
#> 2         2           2   2.582520   129.12602  85.64544        ok
#> 3        20           1  20.398624   101.99312        NA no_before
#> 4        20           2  20.262207   101.31104  65.73144        ok
#> 5       200           1 187.071948    93.53597        NA no_before
#> 6       200           2 226.727415   113.36371  81.08271        ok
```
