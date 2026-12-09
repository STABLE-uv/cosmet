# Transform the values to the scale of the analyses

`transform_response()` sets the scale on which the tests, the MDD and
the principal response curves are computed: \\y = \ln(A x + 1)\\. The
original values are kept in `value`; the transformed ones go to
`response`, and the factor `A` is recorded, because the MDD needs it to
return to the original scale.

## Usage

``` r
transform_response(x, A)
```

## Arguments

- x:

  A
  [`meso_data()`](https://stable-uv.github.io/cosmet/reference/meso_data.md)
  object.

- A:

  Positive factor of the transformation, in the inverse of the unit of
  the values. No default: van den Brink et al. (2000) choose it from the
  lowest non-zero abundance of the data set (see Brock et al. 2015, p.
  1162); Amador et al. (2024) used 33.3 for phytoplankton, 10 for
  zooplankton and 2 for macroinvertebrates (also in
  [amador2024_thresholds](https://stable-uv.github.io/cosmet/reference/amador2024_thresholds.md)).

## Value

`x` with `response = log(A * value + 1)` and
`settings$transform = list(method = "log", A = A)`. Applying it again
replaces the previous transformation (it is always computed from
`value`).

## Missing values and zeros

Zeros become zero; `NA` stays `NA`. Negative values are an error.

## References

van den Brink PJ, Hattink J, Bransen F, Van Donk E, Brock TCM (2000).
Impact of the fungicide carbendazim in freshwater microcosms. II.
Zooplankton, primary producers and final conclusions. *Aquatic
Toxicology* 48, 251–264.
[doi:10.1016/S0166-445X(99)00037-5](https://doi.org/10.1016/S0166-445X%2899%2900037-5)

Brock TCM, Hammers-Wirtz M, Hommen U, Preuss TG, Ratte H-T, Roessink I,
Strauss T, Van den Brink PJ (2015). The minimum detectable difference
(MDD) and the interpretation of treatment-related effects of pesticides
in experimental ecosystems. *Environmental Science and Pollution
Research* 22, 1160–1174.
[doi:10.1007/s11356-014-3398-2](https://doi.org/10.1007/s11356-014-3398-2)

Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
fungicide azoxystrobin in two habitats representative of Mediterranean
coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267,
106828.
[doi:10.1016/j.aquatox.2023.106828](https://doi.org/10.1016/j.aquatox.2023.106828)

## Examples

``` r
counts <- data.frame(
  mesocosm = c("C1", "C2", "T1", "T2"), time = 7,
  treatment = c("control", "control", "high", "high"),
  taxon = "Cloeon", value = c(10, 12, 2, 0)
)
d <- transform_response(meso_data(counts, control = "control", zero_fill = TRUE), A = 2)
d$data[c("value", "response")]
#>   value response
#> 1    10 3.044522
#> 2    12 3.218876
#> 3     2 1.609438
#> 4     0 0.000000
```
