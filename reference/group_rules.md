# Rules to assign taxa to groups

Each rule says how
[`assign_groups()`](https://stable-uv.github.io/cosmet/reference/assign_groups.md)
gives a group to the taxa of one community:

- `rule_community()`: every taxon of the community goes to one group
  (for example the whole phytoplankton);

- `rule_size()`: size classes, from a column of sizes (for example
  individual masses from 'bmassa');

- `rule_diet()`: the type of resource that makes the largest part of the
  diet (for example the diet profiles of 'bwebs');

- `rule_trait()`: the value of a column of the traits (for example the
  functional feeding group of each taxon from a trait database).

## Usage

``` r
rule_community(group)

rule_size(breaks, labels, size_col = "mass")

rule_diet(labels, min_share, mixed = NULL)

rule_trait(column)

amador2024_rules(size_threshold, min_share)
```

## Arguments

- group:

  Name of the group of every taxon of the community.

- breaks:

  Increasing sizes that separate the classes, in the unit of `size_col`.
  No default. A taxon smaller than the first break goes to the first
  class, one equal to a break or larger to the next.

- labels:

  With `rule_size()`, the names of the classes, one more than `breaks`.
  With `rule_diet()`, a character vector named `animal`, `plant` and
  `detritus`: the group of the taxa whose diet is mostly of that type
  (plants are producers and macrophytes; detritus includes microbes).

- size_col:

  Name of the column of sizes (default `"mass"`).

- min_share:

  Minimum share of the diet (0 to 1) in its main type for a taxon to be
  given that group. No default: with 0 every taxon goes to the type of
  its largest share; a higher value (for example 2/3, the share that
  'bwebs' calls dominant) leaves mixed diets to `mixed` or without a
  group.

- mixed:

  `NULL` (default: no group for mixed diets, to be given in `manual`) or
  the name of a group for the taxa whose largest share is below
  `min_share` or tied (for example `"omnivores"`).

- column:

  Name of the column of the traits with the group of each taxon.

- size_threshold:

  Size that separates the microzooplankton (smaller) from the
  macrozooplankton. No default: with the wet masses of
  [azoxy_traits](https://stable-uv.github.io/cosmet/reference/azoxy_traits.md)
  (mg), 0.005 separates the rotifers and nauplii from the cladocerans,
  copepods and ostracods, as in the article.

## Value

An object of class `group_rule` (a list); `amador2024_rules()` returns a
list of them named `phytoplankton`, `zooplankton` and
`macroinvertebrates`.

## Details

`amador2024_rules()` gives the rules of the groups of Amador et al.
(2024).

## References

Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
fungicide azoxystrobin in two habitats representative of Mediterranean
coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267,
106828.
[doi:10.1016/j.aquatox.2023.106828](https://doi.org/10.1016/j.aquatox.2023.106828)

## See also

[`assign_groups()`](https://stable-uv.github.io/cosmet/reference/assign_groups.md).

## Examples

``` r
rule_size(breaks = c(0.005, 0.05), labels = c("small", "medium", "large"))
#> <group_rule> size ('mass'): < 0.005: small; >= 0.005: medium; >= 0.050: large
rule_diet(c(animal = "predators", plant = "grazers", detritus = "detritivores"),
          min_share = 0.5, mixed = "omnivores")
#> <group_rule> main type of diet (min_share = 0.5): animal -> predators, plant -> grazers, detritus -> detritivores; mixed -> omnivores
str(amador2024_rules(size_threshold = 0.005, min_share = 0))
#> List of 3
#>  $ phytoplankton     :List of 2
#>   ..$ by   : chr "community"
#>   ..$ group: chr "phytoplankton"
#>   ..- attr(*, "class")= chr "group_rule"
#>  $ zooplankton       :List of 4
#>   ..$ by      : chr "size"
#>   ..$ breaks  : num 0.005
#>   ..$ labels  : chr [1:2] "microzooplankton" "macrozooplankton"
#>   ..$ size_col: chr "mass"
#>   ..- attr(*, "class")= chr "group_rule"
#>  $ macroinvertebrates:List of 4
#>   ..$ by       : chr "diet"
#>   ..$ labels   : Named chr [1:3] "predators" "herbivores" "detritivores"
#>   .. ..- attr(*, "names")= chr [1:3] "animal" "plant" "detritus"
#>   ..$ min_share: num 0
#>   ..$ mixed    : NULL
#>   ..- attr(*, "class")= chr "group_rule"
```
