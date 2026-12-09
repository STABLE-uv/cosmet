# Insecticide and temperature mesocosm experiment of Hermann et al. (2024)

Phytoplankton, zooplankton and macroinvertebrates, and the decomposition
of leaf litter, in the outdoor mesocosm experiment of Hermann et al.
(2024) in central Spain (Alcalá de Henares, 2021): a factorial design of
the neonicotinoid insecticide imidacloprid (0 or 1 µg/L, applied on days
0, 14 and 28) and three temperature regimes (ambient; elevated, 4 °C
above ambient; and three heatwaves of 7 days, 8 °C above the mean
ambient temperature, 7 days apart), with four replicates (24 mesocosms
of about 850 L). The temperature treatments lasted from day 0 to day 42
(the treatment phase), followed by recovery to day 84. The authors
described with a structural equation model (lavaan) effects of both
stressors that cascade through the food web.
[`vignette("sem-glmm")`](https://stable-uv.github.io/cosmet/articles/sem-glmm.md)
fits structural equation models with responses of other families
(counts, densities, proportions) to these data.

## Usage

``` r
hermann2024

hermann2024_functions

hermann2024_traits
```

## Format

`hermann2024`: a data frame with 23688 rows (one per taxon, mesocosm and
sampling day) and 10 columns:

- community:

  `"phytoplankton"`, `"zooplankton"` or `"macroinvertebrates"`.

- taxon:

  Name of the taxon in the source file (ASCII), such as
  `"Daphnia pulex"` or `"Cloeon sp."`.

- mesocosm:

  Mesocosm number (`"M01"` to `"M24"`), as in `hermann2024_functions`.

- code:

  Code of the mesocosm in the community tables of the source: treatment
  and replicate, such as `"C1HW3"` (see *Mesocosms*).

- treatment:

  `"C0A"` (control), `"C0E"` (elevated temperature), `"C0HW"`
  (heatwaves), `"C1A"` (imidacloprid), `"C1E"` or `"C1HW"`.

- imidacloprid:

  Nominal concentration of imidacloprid (µg/L: 0 or 1).

- temperature:

  Factor: `"ambient"`, `"elevated"` or `"heatwaves"`.

- time:

  Day relative to the first application of imidacloprid: -1, 10, 24, 38,
  52, 66 and 80 for the plankton; -7, 7, 21, 35, 49, 63 and 77 for the
  macroinvertebrates.

- value:

  Density of the taxon (phytoplankton; zooplankton, individuals/L) or
  number of individuals (macroinvertebrates, four bottom traps), as in
  the source. 0 is a taxon not found in the sample; there are no missing
  values. The phytoplankton includes three taxa of ciliates (see
  `hermann2024_traits`).

- unit:

  `"individuals/L"`, `"individuals/sample"` or `NA` (the source does not
  state the unit of the phytoplankton densities).

`hermann2024_functions`: a data frame with 264 rows (24 mesocosms; six
days of microbial decomposition and five of macroinvertebrate feeding)
and 8 columns: `mesocosm`, `treatment`, `imidacloprid`, `temperature`,
`time` (day of collection: 11, 25, 39, 53, 67 (microbial decomposition
only) and 81), `endpoint` (`"microbial_decomposition"`: fine-mesh bags
of 500 µm, or `"macroinvertebrate_feeding"`: coarse-mesh bags), `value`
(proportion of the initial 2 g of poplar leaves, dry mass, lost in the
bag; missing for two samples of `"M18"` that the source leaves without a
percentage) and `unit`.

`hermann2024_traits`: a data frame with 141 rows (one per taxon) and 3
columns: `community`, `taxon` and `taxon_group`, its taxonomic group:
`"insects"`, `"crustaceans"`, `"molluscs"`, `"annelids"`, `"flatworms"`
or `"mites"` (macroinvertebrates); `"cladocerans"`, `"copepods"` (with
the nauplii), `"ostracods"` or `"rotifers"` (zooplankton);
`"phytoplankton"` or `"ciliates"` (counted with the phytoplankton).

## Source

Hermann M, Polazzo F, Cherta Cucala L, Crettaz Minaglia MC,
García-Astillero A, Peeters ETHM, Rico A, Van den Brink PJ (2024). Data
supporting: Combined stress of an insecticide and heatwaves or elevated
temperature induce community and food web effects in a Mediterranean
freshwater ecosystem (version V.1). Zenodo.
[doi:10.5281/zenodo.11520459](https://doi.org/10.5281/zenodo.11520459) .
Licence CC BY 4.0. Built with `data-raw/hermann2024.R` from the tables
of the source as the R package must 0.4.0
(<https://github.com/pabloamadorc/must>) distributes them.

## Mesocosms

The source codes the mesocosms of the community tables by treatment and
replicate number (`"C0A1"`) and those of the other tables by number
(`"M01"`). The replicate number is the rank of the mesocosm number
within its treatment (`"C0A1"` is the ambient control with the lowest
number). This correspondence is not in the source file; the data support
it: within treatments and days, the residual correlation between the
logarithms of the phytoplankton density and of the chlorophyll-a
measured in the morning (in the package must) is 0.49 with it, and at
most 0.42 with 2000 random correspondences within treatments.

## References

Hermann M, Polazzo F, Cherta L, Crettaz-Minaglia M, García-Astillero A,
Peeters ETHM, Rico A, Van den Brink PJ (2024). Combined stress of an
insecticide and heatwaves or elevated temperature induce community and
food web effects in a Mediterranean freshwater ecosystem. *Water
Research* 260, 121903.
[doi:10.1016/j.watres.2024.121903](https://doi.org/10.1016/j.watres.2024.121903)

## See also

[`assign_groups()`](https://stable-uv.github.io/cosmet/reference/assign_groups.md),
[`sem_data()`](https://stable-uv.github.io/cosmet/reference/sem_data.md),
[`fit_sem()`](https://stable-uv.github.io/cosmet/reference/fit_sem.md),
[`sem_scenarios()`](https://stable-uv.github.io/cosmet/reference/sem_scenarios.md),
[`vignette("sem-glmm")`](https://stable-uv.github.io/cosmet/articles/sem-glmm.md).

## Examples

``` r
unique(hermann2024[c("treatment", "imidacloprid", "temperature")])
#>    treatment imidacloprid temperature
#> 1        C1E            1    elevated
#> 8       C0HW            0   heatwaves
#> 15       C1A            1     ambient
#> 50       C0E            0    elevated
#> 57      C1HW            1   heatwaves
#> 92       C0A            0     ambient
table(hermann2024_traits$community, hermann2024_traits$taxon_group)
#>                     
#>                      annelids ciliates cladocerans copepods crustaceans
#>   macroinvertebrates        2        0           0        0           1
#>   phytoplankton             0        3           0        0           0
#>   zooplankton               0        0           7        3           0
#>                     
#>                      flatworms insects mites molluscs ostracods phytoplankton
#>   macroinvertebrates         2      17     1        6         0             0
#>   phytoplankton              0       0     0        0         0            88
#>   zooplankton                0       0     0        0         1             0
#>                     
#>                      rotifers
#>   macroinvertebrates        0
#>   phytoplankton             0
#>   zooplankton              10
aggregate(value ~ endpoint + temperature, data = hermann2024_functions, FUN = mean)
#>                    endpoint temperature     value
#> 1 macroinvertebrate_feeding     ambient 0.1478700
#> 2   microbial_decomposition     ambient 0.1412972
#> 3 macroinvertebrate_feeding    elevated 0.1788833
#> 4   microbial_decomposition    elevated 0.2268681
#> 5 macroinvertebrate_feeding   heatwaves 0.2233950
#> 6   microbial_decomposition   heatwaves 0.2347115
```
