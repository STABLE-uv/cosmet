# Sizes and diets of the taxa of the azoxystrobin experiment

The typical mass of an individual of each taxon of
[azoxy](https://stable-uv.github.io/cosmet/reference/azoxy.md), from the
R package 'bmassa', and its diet, from the R package 'bwebs', to
classify the taxa into trophic groups
([`assign_groups()`](https://stable-uv.github.io/cosmet/reference/assign_groups.md))
and compute biomasses
([`group_totals()`](https://stable-uv.github.io/cosmet/reference/group_totals.md)).

## Usage

``` r
azoxy_traits
```

## Format

A data frame with 108 rows (one per community and taxon of
[azoxy](https://stable-uv.github.io/cosmet/reference/azoxy.md)) and 14
columns:

- community, taxon:

  As in [azoxy](https://stable-uv.github.io/cosmet/reference/azoxy.md).

- mass:

  Typical wet mass of an individual (a cell for the phytoplankton), in
  mg: the median of 'bmassa' for a population of the taxon without
  measured lengths. `NA` for *Vorticella*, "Coccal colony" and
  *Pleurogyra*, which 'bmassa' cannot estimate.

- mass_lower, mass_upper:

  95 % prediction interval of `mass`.

- mass_level:

  Level of the reference data of 'bmassa' from which the mass is
  predicted (`"species"`, `"genus"`, `"family"`, `"order"`, `"class"`).

- animal, producer, macrophyte, microbe, detritus:

  Share of each type of resource in the diet of the consumers (they add
  up to 1): the diet profile of 'bwebs', from the studies of its
  registries that record the taxon or, failing that, its relatives. `NA`
  for the producers and for *Hydra* and *Vorticella*, without records.

- diet_category:

  Category of the profile in 'bwebs': `"carnivore"`, `"herbivore"`,
  `"detritivore"` (two thirds of the diet or more), `"omnivore"` or
  `"herbivore-detritivore"`.

- diet_level:

  Taxon level of the profile (`"exact"`, `"genus"` to `"class"`).

- diet_studies:

  Number of studies behind the profile.

## Source

`data-raw/azoxy_traits.R` in the source of 'cosmet': 'bmassa' 0.7.0 with
its classification of the taxa of this experiment and 'bwebs' 0.8.0 with
the registries of Gray et al. (2015) and GATEWAy (Brose et al. 2019),
both by Amador Crespo and Rico (<https://github.com/STABLE-uv>).

## Details

The masses do not depend on the habitat or the date: they are the
typical masses of the taxa, without measurements from the experiment.
The diets are those recorded for the taxa in other ecosystems; a few are
doubtful for these mesocosms (for example a diet of plants for
*Dugesia*), and
[`assign_groups()`](https://stable-uv.github.io/cosmet/reference/assign_groups.md)
can correct them with `manual`.

## References

Gray C, Figueroa DH, Hudson LN, Ma A, Perkins D, Woodward G (2015).
Joining the dots: an automated method for constructing food webs from
compendia of published interactions. *Food Webs* 5, 11–20.
[doi:10.1016/j.fooweb.2015.09.001](https://doi.org/10.1016/j.fooweb.2015.09.001)

Brose U et al. (2019). Predator traits determine food-web architecture
across ecosystems. *Nature Ecology & Evolution* 3, 919–927.
[doi:10.1038/s41559-019-0899-x](https://doi.org/10.1038/s41559-019-0899-x)

## See also

[`assign_groups()`](https://stable-uv.github.io/cosmet/reference/assign_groups.md),
[`group_totals()`](https://stable-uv.github.io/cosmet/reference/group_totals.md),
[azoxy_links](https://stable-uv.github.io/cosmet/reference/azoxy_links.md).

## Examples

``` r
head(azoxy_traits[azoxy_traits$community == "zooplankton",
                  c("taxon", "mass", "mass_level")])
#>                    taxon         mass mass_level
#> 75            Bosmina_sp 0.0165741682      genus
#> 76  Brachionus angularis 0.0007373529    species
#> 77 Brachionus havanensis 0.0007918326      genus
#> 78             Calanoida 0.0925465588      order
#> 79          Cephalodella 0.0002164292      genus
#> 80       Ceriodaphnia_sp 0.0160500620      genus
```
