# Taxa that can be evaluated

`taxon_eligibility()` summarises how abundant and frequent each taxon is
in the controls, and marks as eligible those that meet the criteria
given. The criteria use the controls only, so a taxon is not excluded
because it declined in the treatments.

## Usage

``` r
taxon_eligibility(x, min_control_mean = NULL, min_control_frequency = NULL)
```

## Arguments

- x:

  A
  [`meso_data()`](https://stable-uv.github.io/cosmet/reference/meso_data.md)
  object.

- min_control_mean:

  `NULL` (default, not used) or the minimum mean value in the control
  samples over all sampling times, in the unit of the data.

- min_control_frequency:

  `NULL` (default, not used) or the minimum proportion (0 to 1) of
  control samples in which the taxon was found.

## Value

A data frame with one row per taxon (C-locale order) and columns
`taxon`, `n_samples` (samples with a known value), `frequency`
(proportion of those with a value above zero, all treatments),
`control_mean` (mean of the known values in the controls, all times),
`control_max_time_mean` (largest of the control means of each time),
`control_frequency`, `n_missing` (unknown values) and `eligible`
(logical: all the criteria given are met; `TRUE` for all taxa when no
criterion is given; `NA` if a criterion cannot be evaluated because the
taxon has no known value in the controls).

## Missing values and zeros

Unknown values (`NA`) are left out of the means and frequencies and
counted in `n_missing`. Zeros count as observed absences.

## Examples

``` r
counts <- data.frame(
  mesocosm = rep(c("C1", "C2", "T1", "T2"), each = 2), time = 7,
  treatment = rep(c("control", "control", "high", "high"), each = 2),
  taxon = rep(c("Cloeon", "Chironomini"), 4),
  value = c(10, 0, 12, 1, 2, 0, 0, 0)
)
d <- meso_data(counts, control = "control", zero_fill = TRUE)
taxon_eligibility(d, min_control_mean = 3)
#>         taxon n_samples frequency control_mean control_max_time_mean
#> 1 Chironomini         4      0.25          0.5                   0.5
#> 2      Cloeon         4      0.75         11.0                  11.0
#>   control_frequency n_missing eligible
#> 1               0.5         0    FALSE
#> 2               1.0         0     TRUE
```
