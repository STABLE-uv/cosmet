# Measured azoxystrobin in the mesocosm experiment

Concentrations of azoxystrobin measured in the water of the 24 mesocosms
of [azoxy](https://stable-uv.github.io/cosmet/reference/azoxy.md)
(Amador et al. 2024). The fungicide was applied twice, on days 0 and 14;
depth-integrated water samples were taken on days 0 (after the
application), 7, 14 (before and after the second application), 21 and 56
in the treated mesocosms, and on days 0, 14 and 56 in the controls, and
analysed by liquid chromatography with tandem mass spectrometry.

## Usage

``` r
azoxy_exposure
```

## Format

A data frame with 126 rows (one per mesocosm and sampling occasion) and
7 columns:

- habitat:

  `"eutrophic_lake"` or `"water_spring"` (character).

- mesocosm:

  Number of the mesocosm in the experimental site (character, `"M01"` to
  `"M24"`). The counts of
  [azoxy](https://stable-uv.github.io/cosmet/reference/azoxy.md)
  identify the mesocosms by treatment and replicate (`tank`);
  [azoxy_functions](https://stable-uv.github.io/cosmet/reference/azoxy_functions.md)
  has both.

- concentration:

  Nominal concentration of azoxystrobin (µg/L); 0 in the controls.

- day:

  Day relative to the first application.

- timing:

  On the days of application (0 and 14), whether the sample was taken
  `"before"` or `"after"` the application; `NA` on other days.

- azoxystrobin:

  Measured concentration (µg/L); `NA` when the sample has no value (see
  `flag`).

- flag:

  `NA`, or: `"not_detected"` (azoxystrobin not detected; controls),
  `"below_0.1"` (reported as below 0.1 µg/L; controls), `"lost"` (the
  bottle broke: mesocosm M17 on day 21) or `"repeated_analysis"`
  (analysed twice; the value is that of the repeated analysis).

## Source

The laboratory table of the experiment; see `data-raw/azoxy_exposure.R`
in the source of 'cosmet'. Licence CC BY 4.0: cite the article when you
use them.

## References

Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
fungicide azoxystrobin in two habitats representative of Mediterranean
coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267,
106828.
[doi:10.1016/j.aquatox.2023.106828](https://doi.org/10.1016/j.aquatox.2023.106828)

## See also

[`meso_exposure()`](https://stable-uv.github.io/cosmet/reference/meso_exposure.md).

## Examples

``` r
head(azoxy_exposure)
#>          habitat mesocosm concentration day timing azoxystrobin         flag
#> 1 eutrophic_lake      M07             0   0  after           NA not_detected
#> 2 eutrophic_lake      M07             0  14  after           NA not_detected
#> 3 eutrophic_lake      M07             0  56   <NA>           NA    below_0.1
#> 4 eutrophic_lake      M09             0   0  after           NA not_detected
#> 5 eutrophic_lake      M09             0  14  after           NA not_detected
#> 6 eutrophic_lake      M09             0  56   <NA>           NA    below_0.1
table(azoxy_exposure$flag, useNA = "ifany")
#> 
#>         below_0.1              lost      not_detected repeated_analysis 
#>                 6                 1                11                 4 
#>              <NA> 
#>               104 
```
