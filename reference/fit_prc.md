# Principal response curves

`fit_prc()` fits the principal response curves (PRC) of van den Brink
and ter Braak (1999) with
[`vegan::prc()`](https://vegandevs.github.io/vegan/reference/prc.html):
a partial redundancy analysis that removes the changes over time shared
by all mesocosms and summarises, on its first axis, how each treatment
departs from the control at each time.

## Usage

``` r
fit_prc(x, taxa = NULL, scaling = "symmetric", orientation = "highest_down")
```

## Arguments

- x:

  A
  [`meso_data()`](https://stable-uv.github.io/cosmet/reference/meso_data.md)
  object, usually after
  [`transform_response()`](https://stable-uv.github.io/cosmet/reference/transform_response.md).

- taxa:

  `NULL` (default, all) or the taxa to include.

- scaling:

  Scaling of the coefficients and taxon weights, as in
  [`vegan::scores.rda()`](https://vegandevs.github.io/vegan/reference/plot.cca.html):
  `"symmetric"` (default), `"sites"`, `"species"` or `"none"`. The first
  three change only the relative size of coefficients and weights;
  `"none"` gives unscaled scores, whose product is not on the scale of
  the analysis.

- orientation:

  `"highest_down"` (default) changes the sign of the axis, which is
  arbitrary, so that the coefficient of largest absolute value of the
  highest treatment is negative; `"none"` keeps the sign of vegan.

## Value

An object of class `meso_prc`, a list with

- `curves`: one row per treatment and time (control included, with
  `cdt = 0`), columns `treatment`, `concentration`, `time` and `cdt`,
  the PRC coefficient;

- `weights`: one row per taxon (C-locale order), columns `taxon` and
  `bk`, the taxon weight. The product \\b_k c\_{dt}\\ is the difference
  between treatment and control fitted by the first axis, on the scale
  of the analysis (except with `scaling = "none"`); positive weights
  follow the curves, negative ones go the opposite way;

- `variance`: a one-row data frame with the total variance, the variance
  explained by time and by treatment (main effect and interaction with
  time), as values and as % of the total, the eigenvalue of the first
  axis and its % of the treatment variance and of the total;

- `model`: the
  [`vegan::prc()`](https://vegandevs.github.io/vegan/reference/prc.html)
  object; `samples`: the samples in the order of the rows of the model;
  `settings`.

## Details

The model is \\Y \sim treatment + treatment:time + Condition(time)\\,
with the control as reference level (vegan uses treatment contrasts).
The coefficients \\c\_{dt}\\ and weights \\b_k\\ are those of
`summary(model, scaling = scaling)`. 'vegan' 2.6-6 or later is needed:
since that version the coefficients are scaled so that \\b_k c\_{dt}\\
is the fitted difference from the control, as in van den Brink and ter
Braak (1999); earlier versions gave coefficients smaller by a constant
factor (the weights do not change).

## Missing values and zeros

The analysis needs a complete table: an unknown value (`NA`) in any
sample is an error. Use `zero_fill = TRUE` in
[`meso_data()`](https://stable-uv.github.io/cosmet/reference/meso_data.md)
if missing taxa are absences, or remove the samples or taxa with unknown
values.

## References

van den Brink PJ, ter Braak CJF (1999). Principal response curves:
analysis of time-dependent multivariate responses of biological
community to stress. *Environmental Toxicology and Chemistry* 18,
138–148.
[doi:10.1002/etc.5620180207](https://doi.org/10.1002/etc.5620180207)

## See also

[`test_prc()`](https://stable-uv.github.io/cosmet/reference/test_prc.md),
[`plot_prc()`](https://stable-uv.github.io/cosmet/reference/plot_prc.md),
[`community_noec()`](https://stable-uv.github.io/cosmet/reference/community_noec.md).

## Examples

``` r
macro <- subset(azoxy, community == "macroinvertebrates" & habitat == "eutrophic_lake")
d <- meso_data(macro, control = "0", zero_fill = FALSE, mesocosm_col = "tank",
               time_col = "day", treatment_col = "concentration",
               concentration_col = "concentration", value_col = "abundance")
prc <- fit_prc(transform_response(d, A = 2))
prc
#> <meso_prc> principal response curves
#> 60 samples, 29 taxa; scale: ln(2 x + 1); scaling: symmetric
#> Variance explained by time: 26.9%, by treatment: 27.7%
#> First axis: 34.7% of the treatment variance (9.6% of the total)
#> Taxa with the largest weights:
#>                      taxon     bk
#>                 Micronecta  1.717
#>                   Caenidae  1.466
#>             Orthocladineae  1.340
#>                Chironomini  1.093
#>   Colymbetes fuscus larvae  0.716
#>                     Cloeon  0.586
#>  Colymbetes fuscus (adult)  0.511
#>       Hydroglyphus geminus -0.388
head(prc$weights[order(-abs(prc$weights$bk)), ])
#>                       taxon        bk
#> 22               Micronecta 1.7170828
#> 2                  Caenidae 1.4663548
#> 24           Orthocladineae 1.3396783
#> 4               Chironomini 1.0926975
#> 7  Colymbetes fuscus larvae 0.7156085
#> 5                    Cloeon 0.5858377
```
