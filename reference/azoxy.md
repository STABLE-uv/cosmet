# Counts of the azoxystrobin mesocosm experiment

Abundances of phytoplankton, zooplankton and macroinvertebrates in the
24 outdoor mesocosms (1230 L) of Amador et al. (2024), with the
communities of two habitats of the Albufera Natural Park (Valencia,
Spain), a eutrophic lake and a water spring, exposed to the fungicide
azoxystrobin: controls and 2, 20 and 200 µg/L, applied twice, on days 0
and 14, three mesocosms each. Samples were taken 7 days before the first
application and 7, 21, 35 and 56 days after it. Each habitat is a
separate experiment.

## Usage

``` r
azoxy
```

## Format

A data frame with 12960 rows (one per community, mesocosm, day and
taxon) and 8 columns:

- habitat:

  `"eutrophic_lake"` or `"water_spring"` (character).

- tank:

  Mesocosm identifier: habitat code (`W` lake, `S` spring),
  concentration and replicate (character).

- concentration:

  Nominal concentration of azoxystrobin (µg/L).

- day:

  Day relative to the first application.

- community:

  `"phytoplankton"`, `"zooplankton"` or `"macroinvertebrates"`.

- taxon:

  Taxon as recorded in the data workbook, with its spelling (character).

- abundance:

  Abundance in `unit`. A zero is a taxon looked for and not found; there
  are no unknown values.

- unit:

  `"cells/mL"` (phytoplankton), `"individuals/L"` (zooplankton) or
  `"individuals/sample"` (macroinvertebrates: the individuals caught in
  the two traps, 30 x 10 cm each, of a mesocosm and date).

## Source

The data workbook of the authors, as distributed in
`inst/extdata/azoxystrobin` of the R package 'bmassa'; see
`data-raw/azoxy.R` in the source of 'cosmet'. Licence CC BY 4.0: cite
the article when you use them.

## References

Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
fungicide azoxystrobin in two habitats representative of Mediterranean
coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267,
106828.
[doi:10.1016/j.aquatox.2023.106828](https://doi.org/10.1016/j.aquatox.2023.106828)

## Examples

``` r
table(azoxy$community, azoxy$habitat)
#>                     
#>                      eutrophic_lake water_spring
#>   macroinvertebrates           1740         1740
#>   phytoplankton                2700         2700
#>   zooplankton                  2040         2040
head(azoxy[azoxy$abundance > 0, ])
#>           habitat  tank concentration day          community
#> 2  eutrophic_lake W-0-1             0  -7 macroinvertebrates
#> 4  eutrophic_lake W-0-1             0  -7 macroinvertebrates
#> 7  eutrophic_lake W-0-1             0  -7 macroinvertebrates
#> 12 eutrophic_lake W-0-1             0  -7 macroinvertebrates
#> 20 eutrophic_lake W-0-1             0  -7 macroinvertebrates
#> 22 eutrophic_lake W-0-1             0  -7 macroinvertebrates
#>                       taxon abundance               unit
#> 2                  Caenidae         1 individuals/sample
#> 4               Chironomini         1 individuals/sample
#> 7  Colymbetes fuscus larvae         1 individuals/sample
#> 12 Dytiscidae (small larva)         4 individuals/sample
#> 20            Lumbriculidae         8 individuals/sample
#> 22               Micronecta         1 individuals/sample
```
