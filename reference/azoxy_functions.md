# Functional endpoints of the azoxystrobin mesocosm experiment

Organic matter decomposition, periphyton colonisation and macrophyte
growth in the 24 mesocosms of
[azoxy](https://stable-uv.github.io/cosmet/reference/azoxy.md) (Amador
et al. 2024), on the sampling days of the communities, as in the
structural equation model of the article. Leaf bags (5 g of dry
*Populus* leaves), polypropylene strips and pots with three shoots of
*Myriophyllum spicatum* and *Ceratophyllum demersum* were collected or
measured every two weeks.

## Usage

``` r
azoxy_functions
```

## Format

A data frame with 360 rows (one per mesocosm, day and endpoint) and 8
columns:

- habitat:

  `"eutrophic_lake"` or `"water_spring"`.

- tank:

  Treatment and replicate of the mesocosm, as in
  [azoxy](https://stable-uv.github.io/cosmet/reference/azoxy.md)
  (`"W-0-1"` etc.).

- mesocosm:

  Number of the mesocosm in the experimental site, as in
  [azoxy_exposure](https://stable-uv.github.io/cosmet/reference/azoxy_exposure.md)
  (`"M01"` to `"M24"`). The replicates of a habitat and concentration in
  [azoxy](https://stable-uv.github.io/cosmet/reference/azoxy.md) are the
  mesocosms in increasing order of their number.

- concentration:

  Nominal concentration of azoxystrobin (µg/L).

- day:

  Sampling day of the communities relative to the first application (-7,
  7, 21, 35 and 56).

- endpoint:

  `"decomposition"` (rate of loss of dry mass of the leaves, g/day),
  `"periphyton"` (colonisation rate of the strips, mg/day) or
  `"macrophytes"` (vertical growth, cm/day: the sum of the mean growth
  of the shoots of the two species).

- value:

  Value of the endpoint; `NA` for the growth of the macrophytes on day
  -7, which was not measured before the first application.

- unit:

  Unit of `value`.

## Source

The table of the structural equation model of the article; see
`data-raw/azoxy_functions.R` in the source of 'cosmet'. Licence CC BY
4.0: cite the article when you use them.

## References

Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
fungicide azoxystrobin in two habitats representative of Mediterranean
coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267,
106828.
[doi:10.1016/j.aquatox.2023.106828](https://doi.org/10.1016/j.aquatox.2023.106828)

## See also

[`sem_data()`](https://stable-uv.github.io/cosmet/reference/sem_data.md).

## Examples

``` r
head(azoxy_functions)
#>          habitat  tank mesocosm concentration day      endpoint      value
#> 1 eutrophic_lake W-0-1      M07             0  -7 decomposition 0.09071429
#> 2 eutrophic_lake W-0-1      M07             0  -7   macrophytes         NA
#> 3 eutrophic_lake W-0-1      M07             0  -7    periphyton 0.03472222
#> 4 eutrophic_lake W-0-1      M07             0   7 decomposition 0.11321429
#> 5 eutrophic_lake W-0-1      M07             0   7   macrophytes 0.86190476
#> 6 eutrophic_lake W-0-1      M07             0   7    periphyton 0.33928571
#>     unit
#> 1  g/day
#> 2 cm/day
#> 3 mg/day
#> 4  g/day
#> 5 cm/day
#> 6 mg/day
aggregate(value ~ endpoint + habitat, data = azoxy_functions, FUN = mean)
#>        endpoint        habitat      value
#> 1 decomposition eutrophic_lake 0.10490298
#> 2   macrophytes eutrophic_lake 0.39057952
#> 3    periphyton eutrophic_lake 0.19582341
#> 4 decomposition   water_spring 0.09970833
#> 5   macrophytes   water_spring 0.38462302
#> 6    periphyton   water_spring 0.04419974
```
