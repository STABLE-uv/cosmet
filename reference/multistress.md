# Simulated multiple-stressor mesocosm experiment

Counts of the taxa of a simulated outdoor mesocosm experiment with two
stressors in a factorial design: an insecticide (0 or 1 µg/L, applied on
day 0) and three temperature regimes (ambient, elevated and heatwaves,
applied from day 0 to day 28), six treatments with four replicates (24
mesocosms), sampled on days -7, 7, 14, 21, 28, 42 and 56. It shows the
structural equation models of designs other than a single concentration
series: several stressors and their interactions, groups from any rule,
delays between groups and periods of the experiment.

## Usage

``` r
multistress

multistress_traits

multistress_functions
```

## Format

`multistress`: a data frame with 4032 rows (one per taxon, mesocosm and
day) and 9 columns:

- community:

  `"phytoplankton"`, `"zooplankton"` or `"macroinvertebrates"`.

- taxon:

  Taxon.

- mesocosm:

  Mesocosm (`"M01"` to `"M24"`).

- treatment:

  `"C"` (control), `"I"` (insecticide), `"E"` (elevated temperature),
  `"EI"`, `"H"` (heatwaves) or `"HI"`.

- insecticide:

  Nominal concentration of the insecticide (µg/L).

- temperature:

  Factor: `"ambient"`, `"elevated"` or `"heatwave"`.

- time:

  Day relative to the start of the stressors.

- value:

  Count: cells/mL (phytoplankton), individuals/L (zooplankton),
  individuals per sample (macroinvertebrates). 0 is an observed absence.

- unit:

  Unit of `value`.

`multistress_traits`: a data frame with 24 rows (one per taxon) and 4
columns: `community`, `taxon`, `mass` (typical wet mass of an individual
of the zooplankton, mg; `NA` for the other taxa) and `ffg` (functional
feeding group of the macroinvertebrates: `"grazers"`, `"shredders"`,
`"collectors"` or `"predators"`; `NA` for the other taxa).

`multistress_functions`: a data frame with 168 rows (one per mesocosm
and day) and 8 columns: `mesocosm`, `treatment`, `insecticide`,
`temperature`, `time`, `endpoint` (`"decomposition"`: leaf-litter
decomposition, which the shredders and the warming speed up), `value`
and `unit` (`"g/day"`).

## Source

Simulated with `data-raw/multistress.R`; released with the package under
the MIT licence.

## Details

The totals of seven groups (phytoplankton, micro- and macrozooplankton,
and grazing, shredding, collecting and predatory macroinvertebrates)
follow known equations on the log scale, sample after sample: the
insecticide lowers the macrozooplankton (-1.2), the shredders (-0.8) and
other macroinvertebrates; the heatwaves lower the macrozooplankton
(-0.6) and raise the microzooplankton and the phytoplankton; insecticide
and heatwaves together lower the macrozooplankton (-0.6) and the
shredders (-0.3) more than their separate effects; the stressors act
with weights that fall after day 28 (recovery). The macrozooplankton
lowers the phytoplankton of the next sample (-0.5) and the
microzooplankton (-0.3); the phytoplankton raises the grazers (0.3);
grazers (0.4) and collectors (0.3) raise the predators. Each mesocosm
has its own level of each group. The counts of each taxon are Poisson
draws around its share of the total of its group. All the values are in
`data-raw/multistress.R`.

## See also

[`assign_groups()`](https://stable-uv.github.io/cosmet/reference/assign_groups.md),
[`sem_data()`](https://stable-uv.github.io/cosmet/reference/sem_data.md),
[`sem_scenarios()`](https://stable-uv.github.io/cosmet/reference/sem_scenarios.md),
[`vignette("sem-designs")`](https://stable-uv.github.io/cosmet/articles/sem-designs.md).

## Examples

``` r
unique(multistress[c("treatment", "insecticide", "temperature")])
#>    treatment insecticide temperature
#> 1          I           1     ambient
#> 8          C           0     ambient
#> 15         H           0    heatwave
#> 22        HI           1    heatwave
#> 29        EI           1    elevated
#> 85         E           0    elevated
multistress_traits[multistress_traits$community == "macroinvertebrates", ]
#>             community         taxon mass        ffg
#> 15 macroinvertebrates      Physella   NA    grazers
#> 16 macroinvertebrates         Radix   NA    grazers
#> 17 macroinvertebrates        Cloeon   NA    grazers
#> 18 macroinvertebrates       Asellus   NA  shredders
#> 19 macroinvertebrates      Gammarus   NA  shredders
#> 20 macroinvertebrates Limnephilidae   NA  shredders
#> 21 macroinvertebrates  Chironomidae   NA collectors
#> 22 macroinvertebrates     Notonecta   NA  predators
#> 23 macroinvertebrates      Ischnura   NA  predators
#> 24 macroinvertebrates    Dytiscidae   NA  predators
aggregate(value ~ temperature + time, data = multistress_functions, FUN = mean)
#>    temperature time      value
#> 1      ambient   -7 0.05724250
#> 2     elevated   -7 0.06301375
#> 3     heatwave   -7 0.05764000
#> 4      ambient    7 0.05485625
#> 5     elevated    7 0.06252500
#> 6     heatwave    7 0.05706875
#> 7      ambient   14 0.05250875
#> 8     elevated   14 0.06390250
#> 9     heatwave   14 0.06128625
#> 10     ambient   21 0.05665250
#> 11    elevated   21 0.06240000
#> 12    heatwave   21 0.06081625
#> 13     ambient   28 0.05278000
#> 14    elevated   28 0.06170000
#> 15    heatwave   28 0.06132500
#> 16     ambient   42 0.05434250
#> 17    elevated   42 0.05939500
#> 18    heatwave   42 0.06056000
#> 19     ambient   56 0.05926500
#> 20    elevated   56 0.05881375
#> 21    heatwave   56 0.05857500
```
