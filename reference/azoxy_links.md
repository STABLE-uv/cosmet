# Potential trophic links among the taxa of the azoxystrobin experiment

The links of the metaweb that the R package 'bwebs' infers for the taxa
of [azoxy](https://stable-uv.github.io/cosmet/reference/azoxy.md) from
published interactions: who could eat whom, not links observed in the
mesocosms.
[`group_links()`](https://stable-uv.github.io/cosmet/reference/group_links.md)
summarises them as links between trophic groups.

## Usage

``` r
azoxy_links
```

## Format

A data frame with one row per link (resource eaten by consumer) and 6
columns:

- resource_community, resource:

  Community and taxon eaten.

- consumer_community, consumer:

  Community and taxon that eats it.

- evidence:

  Taxonomic level of the best record behind the link: `"exact"` (a
  record of the taxa themselves), then `"genus"`, `"family"`, `"order"`
  or `"class"` (records of relatives).

- n_sources:

  Number of studies with records behind the link.

## Source

`data-raw/azoxy_traits.R` in the source of 'cosmet': 'bwebs' 0.8.0 with
its default matching rule and the registries of Gray et al. (2015) and
GATEWAy (Brose et al. 2019).

## Details

Links to detritus and cannibalism are not included.

## References

Gray C, Figueroa DH, Hudson LN, Ma A, Perkins D, Woodward G (2015).
Joining the dots: an automated method for constructing food webs from
compendia of published interactions. *Food Webs* 5, 11–20.
[doi:10.1016/j.fooweb.2015.09.001](https://doi.org/10.1016/j.fooweb.2015.09.001)

Brose U et al. (2019). Predator traits determine food-web architecture
across ecosystems. *Nature Ecology & Evolution* 3, 919–927.
[doi:10.1038/s41559-019-0899-x](https://doi.org/10.1038/s41559-019-0899-x)

## See also

[`group_links()`](https://stable-uv.github.io/cosmet/reference/group_links.md),
[azoxy_traits](https://stable-uv.github.io/cosmet/reference/azoxy_traits.md).

## Examples

``` r
head(azoxy_links)
#>   resource_community                  resource consumer_community   consumer
#> 1 macroinvertebrates           Ceratopogonidae macroinvertebrates Anisoptera
#> 2 macroinvertebrates               Chironomini macroinvertebrates Anisoptera
#> 3 macroinvertebrates                    Cloeon macroinvertebrates Anisoptera
#> 4 macroinvertebrates Colymbetes fuscus (adult) macroinvertebrates Anisoptera
#> 5 macroinvertebrates  Colymbetes fuscus larvae macroinvertebrates Anisoptera
#> 6 macroinvertebrates                 Corixidae macroinvertebrates Anisoptera
#>   evidence n_sources
#> 1    order         1
#> 2    order        10
#> 3    order         3
#> 4    order         3
#> 5    order         2
#> 6    order         3
table(azoxy_links$evidence)
#> 
#>  class  exact family  genus  order 
#>    229     17    418    136    853 
```
