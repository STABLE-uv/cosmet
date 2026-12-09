# Check the design of a mesocosm experiment

`check_design()` reports the replication of every treatment at every
sampling time, the samples that are missing (a mesocosm not sampled at a
time when others were), and the values that are missing or were filled
with zeros. It changes nothing.

## Usage

``` r
check_design(x)
```

## Arguments

- x:

  A
  [`meso_data()`](https://stable-uv.github.io/cosmet/reference/meso_data.md)
  object.

## Value

An object of class `meso_design_check`, a list with `replicates` (a data
frame with one row per treatment and columns `treatment`,
`concentration` and one column per time with the number of sampled
mesocosms), `missing_samples` (mesocosm, treatment and time of every
sample not taken), `value_status` (counts per status), `balanced`
(`TRUE` if every mesocosm was sampled at every time) and `issues`
(character vector of the problems found, empty if none). It prints as a
report.

## Examples

``` r
counts <- data.frame(
  mesocosm = c("C1", "C2", "T1", "T2", "C1", "T1"),
  time = c(7, 7, 7, 7, 14, 14),
  treatment = c("control", "control", "high", "high", "control", "high"),
  taxon = "Cloeon",
  value = c(10, 12, 2, 0, 9, 3)
)
check_design(meso_data(counts, control = "control", zero_fill = TRUE))
#> <meso_design_check>
#> Replicates (mesocosms sampled) per treatment and time:
#>  treatment concentration 7 14
#>    control            NA 2  1
#>       high            NA 2  1
#> 
#> Values: 6 recorded, 0 zero-filled, 0 missing, 0 not recorded
#> Problems:
#> * 2 sample(s) not taken (a mesocosm not sampled at a time).
#> * Some treatment has fewer than 2 replicates at some time: no test is possible there.
#> Samples not taken:
#>  mesocosm treatment time
#>        C2   control   14
#>        T2      high   14
```
