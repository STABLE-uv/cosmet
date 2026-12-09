# No observed effect concentrations

`derive_noec()` turns the tests of
[`test_control()`](https://stable-uv.github.io/cosmet/reference/test_control.md)
into a lowest observed effect concentration (LOEC) and a no observed
effect concentration (NOEC) for every taxon and sampling time, and,
optionally, marks the effects that meet criteria for a consistent,
treatment-related response.

## Usage

``` r
derive_noec(x, pre_times = NULL, criteria = NULL)
```

## Arguments

- x:

  A `meso_test` object from
  [`test_control()`](https://stable-uv.github.io/cosmet/reference/test_control.md).

- pre_times:

  `NULL` (default) or the sampling times before the first application.
  Their results are reported but never selected, and the criterion of
  consistency with the pre-treatment period uses them.

- criteria:

  `NULL` (default: an effect is selected when it is significant, in a
  single direction and after the application) or a set of criteria from
  [`noec_criteria()`](https://stable-uv.github.io/cosmet/reference/noec_criteria.md)
  or
  [`amador2024_criteria()`](https://stable-uv.github.io/cosmet/reference/noec_criteria.md).

## Value

An object of class `meso_noec`, a list with `noec` (a data frame with
one row per taxon and time, in the order of `x$cells`) and `settings`.
The columns of `noec` are `taxon`, `time`, `status` (that of
[`test_control()`](https://stable-uv.github.io/cosmet/reference/test_control.md),
or `"ambiguous_direction"` when effects in both directions are
significant, or `"undefined_step"` when a step of Williams' procedure
could not be computed), `reason`, `direction` (of the effect detected),
`p_value` (Williams: adjusted p-value of the test of the highest
concentration, the smallest of the two directions; Dunnett: smallest
adjusted p-value), `p_loec`, `loec`, `noec` (numeric, concentration
unit; `NA` when there is an effect at the lowest concentration),
`noec_label` (`">200"` when there is no effect at the highest
concentration, `"<2"` when there is one at the lowest, otherwise the
NOEC), `consistent` (every concentration above the LOEC also shows the
effect; always `TRUE` with Williams), `mean_control_value`,
`mean_for_threshold`, `concentration_for_threshold`, `threshold` and
`threshold_unit` (criterion b, in the unit of the data), `crit_a` to
`crit_d` (logical; `NA` when not evaluated), `is_post` and `selected`.

## Details

The LOEC is the lowest concentration at which the effect is significant
in the direction detected, and the NOEC the tested concentration just
below it. With Williams' test the direction is that of the procedure
that rejects at the highest concentration. With Dunnett's test, a
significant concentration with a non-significant one above it gives
`consistent = FALSE`.

The criteria (see
[`noec_criteria()`](https://stable-uv.github.io/cosmet/reference/noec_criteria.md))
are: a. a significant effect in a single direction; b. enough abundance:
for decreases, the mean of the control; for increases, the largest mean
of the concentrations with an effect that exceed the control, at least
`min_abundance` (that of the taxon, when the criteria give one per
taxon); c. means on the original scale that follow the direction of the
effect from the control to the highest concentration (adjacent reversals
smaller than `monotonic_tol` allowed) and differ at the extremes; d. no
effect in the same direction at the pre-treatment samplings (`NA`, so
not selected, if one of them could not be tested).

## Missing values and zeros

Taxa and times that could not be tested keep their `status` and have
`NA` NOEC and criteria.

## References

Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
fungicide azoxystrobin in two habitats representative of Mediterranean
coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267,
106828.
[doi:10.1016/j.aquatox.2023.106828](https://doi.org/10.1016/j.aquatox.2023.106828)
(criteria a to d: Supplementary Text S11).

## See also

[`noec_table()`](https://stable-uv.github.io/cosmet/reference/noec_table.md),
[`plot_noec()`](https://stable-uv.github.io/cosmet/reference/plot_noec.md).

## Examples

``` r
macro <- subset(azoxy, community == "macroinvertebrates" &
                  habitat == "eutrophic_lake" & taxon %in% c("Chironomini", "Cloeon"))
d <- meso_data(macro, control = "0", zero_fill = FALSE, mesocosm_col = "tank",
               time_col = "day", treatment_col = "concentration",
               concentration_col = "concentration", value_col = "abundance",
               unit = "individuals/sample")
d <- transform_response(d, A = 2)
tw <- test_control(d, method = "williams", n_sim = 9999)
noec <- derive_noec(tw, pre_times = -7, criteria = amador2024_criteria("macroinvertebrates"))
noec
#> <meso_noec> from Williams' test (direction: both, alpha = 0.05)
#> Criteria: Amador et al. (2024): macroinvertebrates
#> Status: ok 9, absent 1
#> Effects detected: 1; selected: 1
#> Selected NOECs (concentration unit of the data):
#>        taxon   -7    7   21   35  56
#>  Chironomini <NA> <NA> <NA> <NA> 20↓
noec_table(noec)
#>         taxon   -7    7   21   35   56
#> 1 Chironomini >200 >200 >200 >200  20↓
#> 2      Cloeon >200 >200 <NA> >200 >200
```
