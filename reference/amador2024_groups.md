# Trophic groups of the structural equation model of Amador et al. (2024)

The trophic group of each taxon of
[azoxy](https://stable-uv.github.io/cosmet/reference/azoxy.md) in the
structural equation model of Amador et al. (2024): phytoplankton,
microzooplankton, macrozooplankton, herbivorous macroinvertebrates,
detritivores and predators. The article does not list the taxa of each
group; they were recovered from the table of its model, whose totals by
mesocosm and day they reproduce (exactly for the macroinvertebrates,
within the rounding of the counts of
[azoxy](https://stable-uv.github.io/cosmet/reference/azoxy.md) for the
plankton).

## Usage

``` r
amador2024_groups
```

## Format

A data frame with 108 rows (one per community and taxon of
[azoxy](https://stable-uv.github.io/cosmet/reference/azoxy.md)) and 3
columns:

- community:

  `"macroinvertebrates"`, `"phytoplankton"` or `"zooplankton"`.

- taxon:

  Name of the taxon, as in
  [azoxy](https://stable-uv.github.io/cosmet/reference/azoxy.md).

- group:

  `"phytoplankton"` (every taxon of the phytoplankton counts, the
  ciliates included), `"microzooplankton"` (rotifers, copepod nauplii,
  *Hydra* and *Vorticella*), `"macrozooplankton"` (cladocerans, copepods
  and ostracods), `"herbivores"`, `"detritivores"` (*Dugastella
  valentina* and *Echinogammarus*) or `"predators"` (dragonflies,
  damselflies, water beetles and their larvae, *Notonecta* and
  Gerridae). The herbivores are the other macroinvertebrates, including
  taxa that feed mostly on animals or detritus (*Dugesia*, Hirudinea,
  Hydracarina, *Hydroglyphus geminus*, Lumbriculidae).

## Source

The table of the structural equation model of the article; see
`data-raw/amador2024_groups.R` in the source of 'cosmet'.

## References

Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
fungicide azoxystrobin in two habitats representative of Mediterranean
coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267,
106828.
[doi:10.1016/j.aquatox.2023.106828](https://doi.org/10.1016/j.aquatox.2023.106828)

## See also

[`assign_groups()`](https://stable-uv.github.io/cosmet/reference/assign_groups.md),
[`group_totals()`](https://stable-uv.github.io/cosmet/reference/group_totals.md),
[`amador2024_paths()`](https://stable-uv.github.io/cosmet/reference/amador2024_paths.md).

## Examples

``` r
table(amador2024_groups$community, amador2024_groups$group)
#>                     
#>                      detritivores herbivores macrozooplankton microzooplankton
#>   macroinvertebrates            2         18                0                0
#>   phytoplankton                 0          0                0                0
#>   zooplankton                   0          0               15               19
#>                     
#>                      phytoplankton predators
#>   macroinvertebrates             0         9
#>   phytoplankton                 45         0
#>   zooplankton                    0         0
```
