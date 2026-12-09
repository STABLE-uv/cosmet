# Thresholds of the criteria of Amador et al. (2024)

Abundance thresholds of criterion b, by community, of the criteria of
Amador et al. (2024) for consistent, treatment-related population
effects (described in their Supplementary Text S11), with the factor A
of ln(A x + 1) that the study used for each community.
[`amador2024_criteria()`](https://stable-uv.github.io/cosmet/reference/noec_criteria.md)
reads this table.

## Usage

``` r
amador2024_thresholds
```

## Format

A data frame with 5 rows and 4 columns:

- community:

  `"phytoplankton_large"`, `"phytoplankton_small"`,
  `"microzooplankton"`, `"macrozooplankton"` or `"macroinvertebrates"`.

- A:

  Factor of ln(A x + 1): 33.3 for phytoplankton, 10 for zooplankton and
  2 for macroinvertebrates (Methods of the article).

- min_abundance:

  Minimum mean abundance of criterion b.

- unit:

  Unit of `min_abundance`.

## Source

Supplementary Text S11 and Methods of Amador et al. (2024); see
`data-raw/azoxy.R`.

## References

Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
fungicide azoxystrobin in two habitats representative of Mediterranean
coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267,
106828.
[doi:10.1016/j.aquatox.2023.106828](https://doi.org/10.1016/j.aquatox.2023.106828)

## Examples

``` r
amador2024_thresholds
#>             community    A min_abundance               unit
#> 1 phytoplankton_large 33.3            10           cells/mL
#> 2 phytoplankton_small 33.3           100           cells/mL
#> 3    microzooplankton 10.0            10      individuals/L
#> 4    macrozooplankton 10.0             3      individuals/L
#> 5  macroinvertebrates  2.0             3 individuals/sample
```
