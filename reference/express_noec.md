# A NOEC expressed in different exposure metrics

`express_noec()` expresses no-observed-effect concentrations given as
nominal concentrations (for example those of
[`derive_noec()`](https://stable-uv.github.io/cosmet/reference/derive_noec.md))
in the metrics of the measured exposure of a
[`meso_exposure()`](https://stable-uv.github.io/cosmet/reference/meso_exposure.md)
object: the nominal concentration, the initial and the maximum measured
concentration, and time-weighted averages over several windows, so that
the effect of the choice of metric on the value can be seen.

## Usage

``` r
express_noec(
  x,
  noec,
  windows = c(7, 21, 28),
  method = "trapezoid",
  fit = NULL,
  model = NULL,
  selected = FALSE,
  substance = NULL,
  compartment = NULL
)
```

## Arguments

- x:

  A `meso_exposure` object.

- noec:

  The NOECs: a `meso_noec` object of
  [`derive_noec()`](https://stable-uv.github.io/cosmet/reference/derive_noec.md)
  (its rows, or those with `selected` when `selected = TRUE`), or a
  vector of nominal concentrations of tested treatments.

- windows:

  Lengths of the windows of the time-weighted averages, from the first
  application (default `c(7, 21, 28)`).

- method, fit, model:

  How the time-weighted averages are computed, as in
  [`calc_twa()`](https://stable-uv.github.io/cosmet/reference/calc_twa.md):
  `"trapezoid"` (default) from the measured values, or `"model"` from
  the curves of `fit`.

- selected:

  With a `meso_noec` object, `TRUE` to keep only the NOECs of the
  selected effects (column `selected`; default `FALSE`, all).

- substance, compartment:

  The substance and compartment of the exposure (defaults: the applied
  substance, and the only compartment).

## Value

A data frame with one row per NOEC and metric (and window): with a
`meso_noec` object, `taxon`, `time` and `noec_label` of the NOEC; then
`treatment`, `nominal` (the nominal concentration of the treatment),
`metric` (`"nominal"`, `"initial"`, `"maximum"` or `"twa"`), `window`
(for `"twa"`), `value`, `relation` (`"="`, `"<"` or `">"`), `label` (for
example `"<1.4"`), `pct_nominal` (100 `value` / `nominal`), `unit`,
`status` and `reason`.

## Details

For a NOEC equal to the nominal concentration of a treatment, the
metrics are those of that treatment:

- `nominal`: the nominal concentration;

- `initial`: the mean measured concentration of the first sampling after
  the first application;

- `maximum`: the largest mean measured concentration after the first
  application;

- `twa`: the time-weighted average concentration over each window, from
  the first application
  ([`calc_twa()`](https://stable-uv.github.io/cosmet/reference/calc_twa.md)).

A NOEC below the lowest concentration (`"<c"`, an effect at the lowest
one) is expressed as less than the metrics of the lowest treatment, and
a NOEC above the highest (`">c"`) as more than those of the highest
treatment (`relation` `"<"` or `">"`). A metric that cannot be computed
is `NA` with its `status` and `reason`.

The measured metrics take the mean of the mesocosms of the treatment at
each sampling. Which metric is relevant depends on the effect and on the
exposure profile (the ecotoxicologically relevant concentration of EFSA
2013): the initial or maximum concentration for effects driven by peaks,
a time-weighted average when the effect depends on the cumulative
exposure.

## References

EFSA Panel on Plant Protection Products and their Residues (2013).
Guidance on tiered risk assessment for plant protection products for
aquatic organisms in edge-of-field surface waters. *EFSA Journal* 11(7),
3290.
[doi:10.2903/j.efsa.2013.3290](https://doi.org/10.2903/j.efsa.2013.3290)

## See also

[`calc_twa()`](https://stable-uv.github.io/cosmet/reference/calc_twa.md),
[`derive_noec()`](https://stable-uv.github.io/cosmet/reference/derive_noec.md),
[`compare_nominal()`](https://stable-uv.github.io/cosmet/reference/compare_nominal.md).

## Examples

``` r
expo <- subset(azoxy_exposure, habitat == "eutrophic_lake")
e <- meso_exposure(expo, control = "0", applications = c(0, 14),
                   mesocosm_col = "mesocosm", time_col = "day",
                   treatment_col = "concentration",
                   concentration_col = "concentration",
                   value_col = "azoxystrobin", timing_col = "timing",
                   unit = "µg/L")
# A NOEC of 2 µg/L
express_noec(e, noec = 2)
#>   noec_label treatment nominal  metric window    value relation label
#> 1          2         2       2 nominal     NA 2.000000        =     2
#> 2          2         2       2 initial     NA 1.965941        =  1.97
#> 3          2         2       2 maximum     NA 2.582520        =  2.58
#> 4          2         2       2     twa      7 1.674281        =  1.67
#> 5          2         2       2     twa     21 1.645078        =  1.65
#> 6          2         2       2     twa     28 1.625514        =  1.63
#>   pct_nominal unit status
#> 1   100.00000 µg/L     ok
#> 2    98.29703 µg/L     ok
#> 3   129.12602 µg/L     ok
#> 4    83.71404 µg/L     ok
#> 5    82.25390 µg/L     ok
#> 6    81.27568 µg/L     ok
#>                                                      reason
#> 1                                                      <NA>
#> 2 mean of the samples taken 0 d after the first application
#> 3                                                      <NA>
#> 4                                                      <NA>
#> 5                                                      <NA>
#> 6                                                      <NA>

# The NOECs of the macroinvertebrates
macro <- subset(azoxy, community == "macroinvertebrates" &
                  habitat == "eutrophic_lake")
d <- meso_data(macro, control = "0", zero_fill = FALSE, mesocosm_col = "tank",
               time_col = "day", treatment_col = "concentration",
               concentration_col = "concentration", value_col = "abundance",
               unit = "individuals/sample")
noec <- derive_noec(test_control(transform_response(d, A = 2), method = "dunnett"),
                    pre_times = -7)
head(express_noec(e, noec, selected = TRUE))
#>      taxon time noec_label treatment nominal  metric window    value relation
#> 1 Caenidae   21          2         2       2 nominal     NA 2.000000        =
#> 2 Caenidae   21          2         2       2 initial     NA 1.965941        =
#> 3 Caenidae   21          2         2       2 maximum     NA 2.582520        =
#> 4 Caenidae   21          2         2       2     twa      7 1.674281        =
#> 5 Caenidae   21          2         2       2     twa     21 1.645078        =
#> 6 Caenidae   21          2         2       2     twa     28 1.625514        =
#>   label pct_nominal unit status
#> 1     2   100.00000 µg/L     ok
#> 2  1.97    98.29703 µg/L     ok
#> 3  2.58   129.12602 µg/L     ok
#> 4  1.67    83.71404 µg/L     ok
#> 5  1.65    82.25390 µg/L     ok
#> 6  1.63    81.27568 µg/L     ok
#>                                                      reason
#> 1                                                      <NA>
#> 2 mean of the samples taken 0 d after the first application
#> 3                                                      <NA>
#> 4                                                      <NA>
#> 5                                                      <NA>
#> 6                                                      <NA>
```
