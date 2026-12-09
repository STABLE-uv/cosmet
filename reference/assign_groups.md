# Groups of the taxa from rules by community

`assign_groups()` puts each taxon in a group (for example a trophic or
functional group) with one rule per community: the whole community, size
classes, the main type of the diet or a column of traits (see
[group_rules](https://stable-uv.github.io/cosmet/reference/group_rules.md)).
The groups can then be added up by sample with
[`group_totals()`](https://stable-uv.github.io/cosmet/reference/group_totals.md)
and used in a structural equation model.
[`amador2024_rules()`](https://stable-uv.github.io/cosmet/reference/group_rules.md)
gives the six trophic groups of Amador et al. (2024): phytoplankton,
micro- and macrozooplankton (by size) and herbivorous, detritivorous and
predatory macroinvertebrates (by diet).

## Usage

``` r
assign_groups(traits, rules, manual = NULL)
```

## Arguments

- traits:

  A data frame with one row per taxon and the columns `community` and
  `taxon`, and those that the rules use: sizes for
  [`rule_size()`](https://stable-uv.github.io/cosmet/reference/group_rules.md);
  the diet for
  [`rule_diet()`](https://stable-uv.github.io/cosmet/reference/group_rules.md),
  either the shares `animal`, `producer`, `macrophyte`, `microbe` and
  `detritus` of the diet profiles of 'bwebs' or `animal`, `plant` and
  `detritus`; the column of
  [`rule_trait()`](https://stable-uv.github.io/cosmet/reference/group_rules.md).
  `NA` where unknown.

- rules:

  A list of rules
  ([group_rules](https://stable-uv.github.io/cosmet/reference/group_rules.md))
  named with the communities of `traits`, such as
  `amador2024_rules(size_threshold = 0.005, min_share = 0)` for
  communities named `phytoplankton`, `zooplankton` and
  `macroinvertebrates`. No default. The taxa of a community without a
  rule get no group unless they are in `manual`.

- manual:

  `NULL` (default) or a data frame with the columns `taxon` and `group`
  (and `community` when a taxon name appears in more than one
  community): groups given by the user, which take precedence over the
  rules. Any group name is allowed.

## Value

A data frame with the rows and the order of `traits` and the columns
`community`, `taxon`, `group` (`NA` when no group could be given),
`basis` (`"community"`, `"size"`, `"diet"`, `"trait"` or `"manual"`),
`size`, the shares of the diet `animal`, `plant` (producers and
macrophytes) and `detritus` (detritus and microbes), divided by their
sum, `share` (the share of the main type), `status` (`"assigned"`,
`"no_size"`, `"no_diet"`, `"mixed_diet"`, `"tied_diet"`, `"no_trait"` or
`"other_community"`) and `reason`.

## Details

With
[`rule_diet()`](https://stable-uv.github.io/cosmet/reference/group_rules.md),
two equal largest shares make a tied diet, and a largest share below
`min_share` a mixed one: both go to the group `mixed` if the rule has
one and get no group otherwise. The groups of Amador et al. (2024) do
not always follow their rules: the article counted *Hydra* as
microzooplankton and several predatory or detritivorous
macroinvertebrates as herbivores (see
[amador2024_groups](https://stable-uv.github.io/cosmet/reference/amador2024_groups.md)).

## References

Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
fungicide azoxystrobin in two habitats representative of Mediterranean
coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267,
106828.
[doi:10.1016/j.aquatox.2023.106828](https://doi.org/10.1016/j.aquatox.2023.106828)

## See also

[group_rules](https://stable-uv.github.io/cosmet/reference/group_rules.md),
[`group_totals()`](https://stable-uv.github.io/cosmet/reference/group_totals.md),
[amador2024_groups](https://stable-uv.github.io/cosmet/reference/amador2024_groups.md),
[azoxy_traits](https://stable-uv.github.io/cosmet/reference/azoxy_traits.md).

## Examples

``` r
g <- assign_groups(azoxy_traits, amador2024_rules(size_threshold = 0.005, min_share = 0),
                   manual = data.frame(community = "zooplankton", taxon = "Vorticella",
                                       group = "microzooplankton"))
table(g$group, g$basis)
#>                   
#>                    community diet manual size
#>   detritivores             0    3      0    0
#>   herbivores               0    9      0    0
#>   macrozooplankton         0    0      0   16
#>   microzooplankton         0    0      1   17
#>   phytoplankton           45    0      0    0
#>   predators                0   17      0    0
# Taxa whose group differs from the one of the article
m <- merge(g, amador2024_groups, by = c("community", "taxon"),
           suffixes = c("", "_2024"))
m[m$group != m$group_2024, c("community", "taxon", "group", "group_2024", "share")]
#>             community                taxon            group       group_2024
#> 8  macroinvertebrates            Corixidae        predators       herbivores
#> 10 macroinvertebrates Dugastella valentina        predators     detritivores
#> 13 macroinvertebrates       Echinogammarus        predators     detritivores
#> 17 macroinvertebrates            Hirudinea        predators       herbivores
#> 18 macroinvertebrates          Hydracarina        predators       herbivores
#> 19 macroinvertebrates Hydroglyphus geminus        predators       herbivores
#> 20 macroinvertebrates        Lumbriculidae     detritivores       herbivores
#> 22 macroinvertebrates           Micronecta        predators       herbivores
#> 24 macroinvertebrates       Orthocladineae     detritivores       herbivores
#> 26 macroinvertebrates          Tanytarsini     detritivores       herbivores
#> 28 macroinvertebrates            Tipulidae        predators       herbivores
#> 90        zooplankton                Hydra macrozooplankton microzooplankton
#>        share
#> 8  0.6915011
#> 10 0.4412564
#> 13 0.3840615
#> 17 0.6164918
#> 18 1.0000000
#> 19 0.8156325
#> 20 0.4499092
#> 22 0.5394421
#> 24 0.4532073
#> 26 0.5369468
#> 28 0.3673274
#> 90        NA

# Other rules: functional feeding groups from a column of the traits
head(multistress_traits)
#>       community       taxon  mass  ffg
#> 1 phytoplankton   Chlorella    NA <NA>
#> 2 phytoplankton Scenedesmus    NA <NA>
#> 3 phytoplankton Cryptomonas    NA <NA>
#> 4 phytoplankton    Navicula    NA <NA>
#> 5 phytoplankton Microcystis    NA <NA>
#> 6   zooplankton   Keratella 6e-04 <NA>
rules <- list(phytoplankton = rule_community("phytoplankton"),
              zooplankton = rule_size(0.005, c("microzooplankton", "macrozooplankton")),
              macroinvertebrates = rule_trait("ffg"))
table(assign_groups(multistress_traits, rules)$group)
#> 
#>       collectors          grazers macrozooplankton microzooplankton 
#>                1                3                5                4 
#>    phytoplankton        predators        shredders 
#>                5                3                3 
```
