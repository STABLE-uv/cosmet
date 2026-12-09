# Minimum detectable differences

`calc_mdd()` computes, for every taxon, time and treatment, the minimum
detectable difference (MDD) of the test used in
[`test_control()`](https://stable-uv.github.io/cosmet/reference/test_control.md):
the smallest difference from the control that the test would have
declared significant, with the same variance, degrees of freedom and
critical value. It is returned with the estimated effect and its
confidence interval, because a non-significant result with a small MDD
is not proof that there is no effect.

## Usage

``` r
calc_mdd(x)
```

## Arguments

- x:

  A `meso_test` object from
  [`test_control()`](https://stable-uv.github.io/cosmet/reference/test_control.md).

## Value

A data frame with one row per taxon, time and treatment (order of
`x$tests`), with columns `taxon`, `time`, `treatment`, `concentration`,
`status` (of the taxon and time in
[`test_control()`](https://stable-uv.github.io/cosmet/reference/test_control.md)),
`n_control`, `n_treatment`, `control_value` (control mean on the
original scale: the back-transformed mean \\(e^{\bar y_0} - 1)/A\\ with
[`transform_response()`](https://stable-uv.github.io/cosmet/reference/transform_response.md),
the arithmetic mean otherwise), `difference`, `lower`, `upper` and
`ci_type` (on the scale of the analyses, from
[`test_control()`](https://stable-uv.github.io/cosmet/reference/test_control.md)),
`effect_pct` (difference between the treatment and the control on the
original scale, % of the control), `se`, `df`, `critical_value`, `mdd`
(scale of the analyses), `mdd_value` (original scale), `mdd_pct` (% of
the control) and `mdd_class` (`"0"`, `"I"`, `"II"`, `"III"` or `"IV"`).
Values are `NA` where the taxon and time could not be tested or the
control mean is zero.

## Details

Following Brock et al. (2015, p. 1162, eq. 2): \$\$MDD = t\_{1-\alpha,
df, k} \\ s \sqrt{1/n_0 + 1/n}\$\$ where \\t\\ is the critical value of
the test (Student's t with a single treatment, Williams' critical value
of the step, or Dunnett's critical value; with `direction = "both"`, at
level `alpha / 2` for Williams' test), and \\s\\ the pooled standard
deviation of the same test. Without transformation, \\MDD\\ = 100 \\ MDD
/ \bar x_0\\ (eq. 3). With \\y = \ln(A x + 1)\\ (eq. 5 and 6):
\$\$MDD\_{abu} = \frac{e^{\bar y_0} - e^{\bar y_0 - MDD}}{A}, \quad
MDD\\ = 100 \\ \frac{MDD\_{abu}}{(e^{\bar y_0} - 1)/A}\$\$ with \\\bar
y_0\\ the mean of the transformed control values. These express the MDD
as a decrease; the classes follow Table 1 of Brock et al. (2015): 0
above 100 % (no effect can be determined), I from 90 to 100 %, II from
70 to 90 %, III from 50 to 70 % and IV below 50 % (small effects can be
determined). A value on a boundary goes to the class above it (for
example 70 % is class II), except 100 %, which is class I.

This MDD has no power term: a true difference equal to it is detected
about half of the time. Mair et al. (2020) recommend judging
non-significant results with the confidence interval of the effect,
which is why it is returned alongside.

## References

Brock TCM, Hammers-Wirtz M, Hommen U, Preuss TG, Ratte H-T, Roessink I,
Strauss T, Van den Brink PJ (2015). The minimum detectable difference
(MDD) and the interpretation of treatment-related effects of pesticides
in experimental ecosystems. *Environmental Science and Pollution
Research* 22, 1160–1174.
[doi:10.1007/s11356-014-3398-2](https://doi.org/10.1007/s11356-014-3398-2)

Mair MM, Kattwinkel M, Jakoby O, Hartig F (2020). The minimum detectable
difference (MDD) concept for establishing trust in nonsignificant
results: a critical review. *Environmental Toxicology and Chemistry* 39,
2109–2123. [doi:10.1002/etc.4847](https://doi.org/10.1002/etc.4847)

## See also

[`test_control()`](https://stable-uv.github.io/cosmet/reference/test_control.md),
[`plot_mdd()`](https://stable-uv.github.io/cosmet/reference/plot_mdd.md).

## Examples

``` r
macro <- subset(azoxy, community == "macroinvertebrates" &
                  habitat == "eutrophic_lake" & taxon %in% c("Chironomini", "Cloeon"))
d <- meso_data(macro, control = "0", zero_fill = FALSE, mesocosm_col = "tank",
               time_col = "day", treatment_col = "concentration",
               concentration_col = "concentration", value_col = "abundance")
d <- transform_response(d, A = 2)
mdd <- calc_mdd(test_control(d, method = "dunnett"))
mdd[mdd$concentration == 200, c("taxon", "time", "mdd_pct", "mdd_class")]
#>          taxon time   mdd_pct mdd_class
#> 3  Chironomini   -7  88.97605        II
#> 6  Chironomini    7  98.52291         I
#> 9  Chironomini   21  75.90661        II
#> 12 Chironomini   35  72.60744        II
#> 15 Chironomini   56  89.92697        II
#> 18      Cloeon   -7        NA      <NA>
#> 21      Cloeon    7        NA      <NA>
#> 24      Cloeon   21        NA      <NA>
#> 27      Cloeon   35  98.73854         I
#> 30      Cloeon   56 115.40573         0
```
