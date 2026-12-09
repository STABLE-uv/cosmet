# Criteria for consistent, treatment-related effects

`noec_criteria()` collects the criteria that
[`derive_noec()`](https://stable-uv.github.io/cosmet/reference/derive_noec.md)
applies to select the effects to report. `amador2024_criteria()` gives
the four criteria of Amador et al. (2024), described in their
Supplementary Text S11, with the abundance thresholds of the communities
in
[amador2024_thresholds](https://stable-uv.github.io/cosmet/reference/amador2024_thresholds.md).

## Usage

``` r
noec_criteria(
  min_abundance = NULL,
  abundance_unit = NULL,
  monotonic = FALSE,
  monotonic_tol = 0,
  pretreatment = FALSE
)

amador2024_criteria(community)
```

## Arguments

- min_abundance:

  `NULL` (default, criterion b not applied), the minimum mean abundance
  (control mean for decreases, mean of the affected concentration for
  increases) for all the taxa, or a vector with one minimum per taxon,
  named by the taxon (for example `c(Keratella = 10, Daphnia_sp = 3)`).
  With one per taxon, every taxon of the data needs one; taxa that are
  not in the data are ignored.

- abundance_unit:

  Unit of `min_abundance`, or `NULL` for the unit of the data. When both
  are known and differ, `min_abundance` is converted (`"cells/mL"` and
  `"cells/L"`; `"individuals/mL"`, `"individuals/L"` and
  `"individuals/m3"`); other differences are an error.

- monotonic:

  If `TRUE`, criterion c: means on the original scale must follow the
  direction of the effect. Default `FALSE`.

- monotonic_tol:

  Largest reversal allowed between adjacent means in criterion c, in the
  unit of the data (default 0, none).

- pretreatment:

  If `TRUE`, criterion d: no effect in the same direction at the
  pre-treatment samplings (`pre_times` of
  [`derive_noec()`](https://stable-uv.github.io/cosmet/reference/derive_noec.md)).
  Default `FALSE`.

- community:

  One of `"phytoplankton_large"`, `"phytoplankton_small"`,
  `"microzooplankton"`, `"macrozooplankton"` and `"macroinvertebrates"`
  (see
  [amador2024_thresholds](https://stable-uv.github.io/cosmet/reference/amador2024_thresholds.md)),
  for all the taxa; or, for data that mix communities with different
  thresholds (rotifers and crustaceans in the zooplankton, or small and
  large phytoplankton), a vector with the community of each taxon, named
  by the taxon. Their thresholds must share a unit.

## Value

An object of class `cosmet_criteria`: a list with the arguments,
`communities` (the community of each taxon, when `amador2024_criteria()`
gets one per taxon) and `source`.

## References

Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
fungicide azoxystrobin in two habitats representative of Mediterranean
coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267,
106828.
[doi:10.1016/j.aquatox.2023.106828](https://doi.org/10.1016/j.aquatox.2023.106828)

## Examples

``` r
noec_criteria(min_abundance = 5, monotonic = TRUE)
#> <cosmet_criteria> given by the user
#> a. significant effect in a single direction
#> b. minimum abundance: 5 (unit of the data)
#> c. monotonic means: yes (tolerance 0)
#> d. no effect before the application: not applied
amador2024_criteria("macroinvertebrates")
#> <cosmet_criteria> Amador et al. (2024): macroinvertebrates
#> a. significant effect in a single direction
#> b. minimum abundance: 3 individuals/sample
#> c. monotonic means: yes (tolerance 0)
#> d. no effect before the application: yes

# Zooplankton: 10 individuals/L for rotifers (microzooplankton) and 3 for
# cladocerans and copepods (macrozooplankton), in a single call
amador2024_criteria(c(Keratella = "microzooplankton", Polyarthra = "microzooplankton",
                      Daphnia_sp = "macrozooplankton", Calanoida = "macrozooplankton"))
#> <cosmet_criteria> Amador et al. (2024): microzooplankton and macrozooplankton
#> a. significant effect in a single direction
#> b. minimum abundance: 10 individuals/L for microzooplankton (2 taxa) and 3 for macrozooplankton (2 taxa)
#> c. monotonic means: yes (tolerance 0)
#> d. no effect before the application: yes
```
