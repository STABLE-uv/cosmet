# Totals of trophic groups by sample

`group_totals()` adds up the abundance or the biomass of the taxa of
each group in each sample (mesocosm and time), from one or several
communities. These totals are the variables of a structural equation
model such as that of Amador et al. (2024).

## Usage

``` r
group_totals(
  x,
  groups,
  measure,
  masses = NULL,
  mass_unit = NULL,
  na_rm = FALSE
)
```

## Arguments

- x:

  A
  [`meso_data()`](https://stable-uv.github.io/cosmet/reference/meso_data.md)
  object, or a named list of them, one per community (for example
  `list(phytoplankton = ..., zooplankton = ...)`); the names are matched
  with the column `community` of `groups`.

- groups:

  A data frame with the columns `taxon` and `group` (and `community`
  when `x` is a list), such as
  [amador2024_groups](https://stable-uv.github.io/cosmet/reference/amador2024_groups.md)
  or the result of
  [`assign_groups()`](https://stable-uv.github.io/cosmet/reference/assign_groups.md).
  Taxa with `NA` as group, or not in `groups`, are left out of the
  totals.

- measure:

  `"abundance"` or `"biomass"`. No default: Amador et al. (2024) used
  the total abundance; the biomass weighs each individual by its mass.

- masses:

  With `measure = "biomass"`: a data frame with the columns `taxon` and
  `mass` (and `community` when `x` is a list), the mass of an individual
  (or cell) of each taxon, such as the column `mass` of
  [azoxy_traits](https://stable-uv.github.io/cosmet/reference/azoxy_traits.md).

- mass_unit:

  With `measure = "biomass"`: the unit of `mass` (for example `"mg"`).

- na_rm:

  `FALSE` (default): a total is `NA` when a taxon of the group has an
  unknown value in the sample. `TRUE`: the sum of the known values, with
  the number of unknown ones in `n_missing`.

## Value

A data frame (class `meso_group_totals`) with one row per community,
group and sample, ordered by community, group, mesocosm and time, and
the columns `community`, `group`, `mesocosm`, `time`, `treatment`,
`concentration`, `value` (the total), `unit`, `n_taxa`, `n_missing` and
`status` (`"complete"`, `"missing"` or `"partial"`). The attributes
`measure` and `unassigned` (the taxa left out) go with it.

## Details

The biomass of a taxon in a sample is its value times its mass; the mass
of a taxon is the same in all samples and its uncertainty (for example
the prediction interval of 'bmassa') is not carried into the totals. A
taxon without a mass is an error only where it is present: absent, it
weighs nothing. The unit of a biomass total is the unit of the mass over
the basis of the abundance: `"mg/L"` for individuals per litre and
masses in mg.

## See also

[`assign_groups()`](https://stable-uv.github.io/cosmet/reference/assign_groups.md),
[`sem_data()`](https://stable-uv.github.io/cosmet/reference/sem_data.md).

## Examples

``` r
zoo <- meso_data(subset(azoxy, community == "zooplankton"), mesocosm_col = "tank",
                 time_col = "day", treatment_col = "concentration",
                 concentration_col = "concentration", value_col = "abundance",
                 control = "0", zero_fill = FALSE, unit = "individuals/L")
tot <- group_totals(list(zooplankton = zoo), amador2024_groups, measure = "abundance")
head(tot)
#>     community            group mesocosm time treatment concentration  value
#> 1 zooplankton microzooplankton    S-0-1   -7         0             0  221.6
#> 2 zooplankton microzooplankton    S-0-1    7         0             0 1399.4
#> 3 zooplankton microzooplankton    S-0-1   21         0             0  393.1
#> 4 zooplankton microzooplankton    S-0-1   35         0             0  267.2
#> 5 zooplankton microzooplankton    S-0-1   56         0             0  405.7
#> 6 zooplankton microzooplankton    S-0-2   -7         0             0  231.0
#>            unit n_taxa n_missing   status
#> 1 individuals/L     19         0 complete
#> 2 individuals/L     19         0 complete
#> 3 individuals/L     19         0 complete
#> 4 individuals/L     19         0 complete
#> 5 individuals/L     19         0 complete
#> 6 individuals/L     19         0 complete
# Biomass with the masses of bmassa; Vorticella has no mass and is left out
g <- amador2024_groups
g$group[g$taxon == "Vorticella"] <- NA
totb <- group_totals(list(zooplankton = zoo), g, measure = "biomass",
                     masses = azoxy_traits, mass_unit = "mg")
#> Warning: 1 taxon without a group is left out of the totals: Vorticella (zooplankton).
head(totb)
#>     community            group mesocosm time treatment concentration     value
#> 1 zooplankton microzooplankton    S-0-1   -7         0             0 1.1213992
#> 2 zooplankton microzooplankton    S-0-1    7         0             0 2.3218469
#> 3 zooplankton microzooplankton    S-0-1   21         0             0 1.0375604
#> 4 zooplankton microzooplankton    S-0-1   35         0             0 1.3849777
#> 5 zooplankton microzooplankton    S-0-1   56         0             0 0.5723045
#> 6 zooplankton microzooplankton    S-0-2   -7         0             0 1.6129029
#>   unit n_taxa n_missing   status
#> 1 mg/L     18         0 complete
#> 2 mg/L     18         0 complete
#> 3 mg/L     18         0 complete
#> 4 mg/L     18         0 complete
#> 5 mg/L     18         0 complete
#> 6 mg/L     18         0 complete
```
