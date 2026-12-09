# Compare every treatment with the control

`test_control()` compares, for every taxon (or variable) and sampling
time, each treatment with the control on the scale of the analyses (see
[`transform_response()`](https://stable-uv.github.io/cosmet/reference/transform_response.md)),
with Williams' step-down test or with Dunnett's test. Its result feeds
[`derive_noec()`](https://stable-uv.github.io/cosmet/reference/derive_noec.md)
and
[`calc_mdd()`](https://stable-uv.github.io/cosmet/reference/calc_mdd.md).

## Usage

``` r
test_control(
  x,
  method,
  direction = "both",
  alpha = 0.05,
  taxa = NULL,
  na_rm = FALSE,
  step_variance = "all",
  n_sim = 99999,
  seed = 123
)
```

## Arguments

- x:

  A
  [`meso_data()`](https://stable-uv.github.io/cosmet/reference/meso_data.md)
  object.

- method:

  `"williams"` or `"dunnett"`; no default. Williams' test assumes that
  the response is monotonic in the concentration and needs
  concentrations; Dunnett's test does not assume a monotonic response.

- direction:

  `"both"` (default), `"decrease"` or `"increase"`: the effects looked
  for.

- alpha:

  Significance level for the procedure of each taxon and time (default
  0.05, the level used by Amador et al. 2024).

- taxa:

  `NULL` (default, all) or a character vector with the taxa to analyse,
  for example those marked as eligible by
  [`taxon_eligibility()`](https://stable-uv.github.io/cosmet/reference/taxon_eligibility.md).

- na_rm:

  If `FALSE` (default), a taxon and time with an unknown value (`NA`) is
  not tested (`status = "missing_values"`). If `TRUE`, the unknown
  values are left out and the test uses the remaining replicates
  (`n_missing` says how many were left out).

- step_variance:

  Williams' test only: `"all"` (default) uses, at every step of the
  procedure, the isotonic means estimated from all the doses and the
  variance pooled over all groups (Williams 1971, 1972); `"reduced"`
  re-analyses at each step the design without the higher doses, with the
  isotonic mean and pooled variance of the control and the doses up to
  the one tested (the original analysis script of the package authors).
  The two can give different NOECs: `"all"` has more degrees of freedom;
  `"reduced"` is not affected by the variance of the higher doses.

- n_sim:

  Number of simulated draws of the null distribution of Williams'
  statistic (default 99999). Not used by Dunnett's test.

- seed:

  Seed of the simulation of Williams' null distribution (default 123).
  With a number, results are reproducible and the global random number
  stream is restored afterwards; every replication pattern is simulated
  from this seed, so the result of a taxon does not depend on the other
  taxa analysed. `NULL` uses the current stream.

## Value

An object of class `meso_test`, a list with

- `tests`: one row per taxon, time, treatment and direction tested, in
  the order taxon (C locale), time, direction and concentration (or
  treatment), with columns `taxon`, `time`, `treatment`,
  `concentration`, `direction` (`"decrease"`, `"increase"`, or `"both"`
  for the two-sided Dunnett test), `n_control`, `n_treatment`,
  `mean_control_value` and `mean_treatment_value` (arithmetic means of
  the values, in the unit of the data), `mean_control` and
  `mean_treatment` (means on the scale of the analyses), `difference`
  (treatment minus control, scale of the analyses), `se` and `df` (its
  standard error and degrees of freedom), `critical_value` (of the test
  statistic at the level used), `lower` and `upper` (confidence interval
  of the difference, level `1 - alpha`), `ci_type` (`"simultaneous"` for
  Dunnett, `"marginal"` for Williams), `tested`, `statistic` (oriented
  so that large values are evidence for the direction of the row; signed
  for `"both"`), `p_value` (Williams: one-sided p-value of the step;
  Dunnett: single-step adjusted p-value), `p_adjusted` (Williams:
  `p_value` times the number of directions, at most 1; Dunnett: equal to
  `p_value`) and `significant` (`p_adjusted < alpha`; `NA` if not
  tested);

- `cells`: one row per taxon and time with `status` (`"ok"`, `"absent"`
  (all values zero), `"no_data"`, `"missing_values"`,
  `"insufficient_replicates"` (a group with fewer than two values) or
  `"zero_residual_variance"`), `reason`, `n_values` and `n_missing`;

- `settings`: the method and options used, the transformation and the
  order of the treatments.

## Details

**Williams.** The step that tests dose \\i\\ uses \$\$\bar t_i =
\frac{\hat M_i - \bar y_0}{s \sqrt{1/n_i + 1/n_0}}\$\$ where \\\hat
M_i\\ is the maximum-likelihood estimate of the mean of dose \\i\\ under
a monotonic response. With `step_variance = "all"`, \\\hat M_i =
\max\_{u \le i} \min\_{v \ge i} \sum\_{j=u}^{v} n_j \bar y_j /
\sum\_{j=u}^{v} n_j\\ over all doses and \\s^2\\ is the variance pooled
over all groups (Williams 1971); with `"reduced"`, \\\hat M_i\\ is the
largest weighted mean of doses \\u, \dots, i\\ and \\s^2\\ the variance
pooled over the control and doses \\1, \dots, i\\. For decreases the
means change sign. The test starts at the highest dose and stops at the
first non-significant one. The null distribution of \\\bar t_i\\
(Williams' distribution for \\i\\ doses with the degrees of freedom of
\\s\\; normal errors, common variance) is simulated with `n_sim` draws
and the actual replication; with a single dose it is Student's t. With
`direction = "both"` the two one-sided procedures are run and their
p-values doubled (Bonferroni).

**Dunnett.** \\t_i = (\bar y_i - \bar y_0) / (s \sqrt{1/n_i + 1/n_0})\\
with the variance pooled over all groups; adjusted p-values and critical
values come from the multivariate t distribution of the \\t_i\\
(two-sided: their maximum absolute value), computed by numerical
integration. Confidence intervals are simultaneous.

## Missing values and zeros

Zeros are observed values. Unknown values stop the test of that taxon
and time unless `na_rm = TRUE`. A taxon whose values are all zero at a
time is `"absent"` and not tested.

## Assumptions

Values are independent between mesocosms and, on the scale of the
analyses, normal with a common variance in all treatments. Williams'
test also assumes that the mean response is monotonic in the
concentration.

## Reproducibility

Williams' p-values have a Monte Carlo error of about \\\sqrt{p (1 - p) /
n\_{sim}}\\. The same seed can give different draws in other versions of
R.

## References

Williams DA (1971). A test for differences between treatment means when
several dose levels are compared with a zero dose control. *Biometrics*
27, 103–117. [doi:10.2307/2528930](https://doi.org/10.2307/2528930)

Williams DA (1972). The comparison of several dose levels with a zero
dose control. *Biometrics* 28, 519–531.
[doi:10.2307/2556164](https://doi.org/10.2307/2556164)

Dunnett CW (1955). A multiple comparison procedure for comparing several
treatments with a control. *Journal of the American Statistical
Association* 50, 1096–1121.
[doi:10.1080/01621459.1955.10501294](https://doi.org/10.1080/01621459.1955.10501294)

## See also

[`derive_noec()`](https://stable-uv.github.io/cosmet/reference/derive_noec.md),
[`calc_mdd()`](https://stable-uv.github.io/cosmet/reference/calc_mdd.md).

## Examples

``` r
macro <- subset(azoxy, community == "macroinvertebrates" &
                  habitat == "eutrophic_lake" & taxon %in% c("Chironomini", "Cloeon"))
d <- meso_data(macro, control = "0", zero_fill = FALSE, mesocosm_col = "tank",
               time_col = "day", treatment_col = "concentration",
               concentration_col = "concentration", value_col = "abundance")
d <- transform_response(d, A = 2)
tw <- test_control(d, method = "williams", n_sim = 9999)
tw
#> <meso_test> Williams' test, direction: both, alpha = 0.05
#> Scale: ln(2 x + 1); 10 taxa x times
#> Steps: variance and isotonic means of all groups; null distribution: 9,999 simulated draws, seed 123
#> Status of the taxa x times: ok 9, absent 1
#> Taxa x times with a significant difference from the control: 1
td <- test_control(d, method = "dunnett")
head(as.data.frame(td))
#>         taxon time treatment concentration direction n_control n_treatment
#> 1 Chironomini   -7         2             2      both         3           3
#> 2 Chironomini   -7        20            20      both         3           3
#> 3 Chironomini   -7       200           200      both         3           3
#> 4 Chironomini    7         2             2      both         3           3
#> 5 Chironomini    7        20            20      both         3           3
#> 6 Chironomini    7       200           200      both         3           3
#>   mean_control_value mean_treatment_value mean_control mean_treatment
#> 1            7.00000              7.00000     2.310165       2.611596
#> 2            7.00000             17.66667     2.310165       3.531168
#> 3            7.00000             16.66667     2.310165       3.531352
#> 4           15.66667             22.33333     2.951555       3.585279
#> 5           15.66667             10.33333     2.951555       2.892139
#> 6           15.66667              5.00000     2.951555       1.836463
#>    difference        se df critical_value      lower    upper      ci_type
#> 1  0.30143111 0.5614362  8       2.879662 -1.3153150 1.918177 simultaneous
#> 2  1.22100336 0.5614362  8       2.879662 -0.3957427 2.837749 simultaneous
#> 3  1.22118722 0.5614362  8       2.879662 -0.3955589 2.837933 simultaneous
#> 4  0.63372400 0.9425442  8       2.879662 -2.0804843 3.347932 simultaneous
#> 5 -0.05941608 0.9425442  8       2.879662 -2.7736243 2.654792 simultaneous
#> 6 -1.11509220 0.9425442  8       2.879662 -3.8293005 1.599116 simultaneous
#>   tested   statistic   p_value p_adjusted significant
#> 1   TRUE  0.53689295 0.9075657  0.9075657       FALSE
#> 2   TRUE  2.17478577 0.1419505  0.1419505       FALSE
#> 3   TRUE  2.17511324 0.1418826  0.1418826       FALSE
#> 4   TRUE  0.67235467 0.8413841  0.8413841       FALSE
#> 5   TRUE -0.06303797 0.9998046  0.9998046       FALSE
#> 6   TRUE -1.18306621 0.5315925  0.5315925       FALSE
```
