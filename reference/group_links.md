# Trophic links between groups

`group_links()` summarises a food web among taxa (such as the potential
links of the metaweb of 'bwebs',
[azoxy_links](https://stable-uv.github.io/cosmet/reference/azoxy_links.md))
as links between the trophic groups of the taxa.
[`sem_model()`](https://stable-uv.github.io/cosmet/reference/sem_model.md)
uses them for a model whose paths follow the food web.

## Usage

``` r
group_links(links, groups)
```

## Arguments

- links:

  A data frame with one row per trophic link and the columns `resource`
  and `consumer` (taxa), and `resource_community` and
  `consumer_community` when `groups` has a column `community`.

- groups:

  A data frame with the columns `taxon` and `group` (and `community`),
  such as the result of
  [`assign_groups()`](https://stable-uv.github.io/cosmet/reference/assign_groups.md).

## Value

A data frame with one row per pair of groups with at least one link,
ordered by consumer and resource group, and the columns
`resource_group`, `consumer_group`, `n_links` (links between their
taxa), `n_consumers` (taxa of the consumer group that eat at least one
taxon of the resource group), `consumers_in_group` (taxa of the consumer
group in `groups`), `prop_consumers`, `n_resources`,
`resources_in_group`, `prop_resources` and `within` (`TRUE` for links
inside a group). Links of taxa without a group are left out (attribute
`unassigned`).

## Details

A food web of potential links connects almost every pair of groups. The
proportions help to keep only the links that characterise a group: for
example, links that at least half of the taxa of the consumer group have
(`prop_consumers >= 0.5`). That choice is part of the hypothesis of the
model and is left to the user.

## See also

[`sem_model()`](https://stable-uv.github.io/cosmet/reference/sem_model.md),
[azoxy_links](https://stable-uv.github.io/cosmet/reference/azoxy_links.md).

## Examples

``` r
g <- assign_groups(azoxy_traits, amador2024_rules(size_threshold = 0.005, min_share = 0),
                   manual = data.frame(community = "zooplankton", taxon = "Vorticella",
                                       group = "microzooplankton"))
gl <- group_links(azoxy_links, g)
gl[gl$prop_consumers >= 0.5 & !gl$within, ]
#>      resource_group   consumer_group n_links n_consumers consumers_in_group
#> 1     phytoplankton microzooplankton     160          17                 18
#> 6     phytoplankton macrozooplankton     352          15                 16
#> 7  microzooplankton macrozooplankton     116          11                 16
#> 11    phytoplankton       herbivores     146           9                  9
#> 17    phytoplankton     detritivores      51           3                  3
#> 18 microzooplankton     detritivores       2           2                  3
#> 19 macrozooplankton     detritivores      24           2                  3
#> 20       herbivores     detritivores       6           2                  3
#> 22        predators     detritivores       6           2                  3
#> 24 microzooplankton        predators      12          12                 17
#> 25 macrozooplankton        predators     140          13                 17
#> 26       herbivores        predators      83          17                 17
#> 27     detritivores        predators      44          17                 17
#>    prop_consumers n_resources resources_in_group prop_resources within
#> 1       0.9444444          33                 45     0.73333333  FALSE
#> 6       0.9375000          35                 45     0.77777778  FALSE
#> 7       0.6875000          17                 18     0.94444444  FALSE
#> 11      1.0000000          25                 45     0.55555556  FALSE
#> 17      1.0000000          23                 45     0.51111111  FALSE
#> 18      0.6666667           1                 18     0.05555556  FALSE
#> 19      0.6666667          12                 16     0.75000000  FALSE
#> 20      0.6666667           3                  9     0.33333333  FALSE
#> 22      0.6666667           3                 17     0.17647059  FALSE
#> 24      0.7058824           1                 18     0.05555556  FALSE
#> 25      0.7647059          15                 16     0.93750000  FALSE
#> 26      1.0000000           9                  9     1.00000000  FALSE
#> 27      1.0000000           3                  3     1.00000000  FALSE
```
