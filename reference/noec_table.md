# Tables of NOECs for reports

`noec_table()` lays out the NOECs of
[`derive_noec()`](https://stable-uv.github.io/cosmet/reference/derive_noec.md)
or
[`community_noec()`](https://stable-uv.github.io/cosmet/reference/community_noec.md)
with one row per taxon and one column per sampling time.

## Usage

``` r
noec_table(x, selected = FALSE, arrows = TRUE)
```

## Arguments

- x:

  A `meso_noec` object.

- selected:

  If `FALSE` (default), every NOEC; if `TRUE`, only the effects selected
  (the other cells are `NA`) and only the taxa with at least one.

- arrows:

  If `TRUE` (default), an arrow after the NOEC of the effects with a
  direction: up for increases, down for decreases.

## Value

A data frame with a column `taxon` and one character column per sampling
time (named with the time). Cells are `NA` where no NOEC could be
derived.

## Examples

``` r
macro <- subset(azoxy, community == "macroinvertebrates" &
                  habitat == "eutrophic_lake" & taxon %in% c("Chironomini", "Cloeon"))
d <- meso_data(macro, control = "0", zero_fill = FALSE, mesocosm_col = "tank",
               time_col = "day", treatment_col = "concentration",
               concentration_col = "concentration", value_col = "abundance")
d <- transform_response(d, A = 2)
noec <- derive_noec(test_control(d, method = "dunnett"), pre_times = -7)
noec_table(noec)
#>         taxon   -7    7   21   35   56
#> 1 Chironomini >200 >200 >200 >200 >200
#> 2      Cloeon >200 >200 <NA>  <2↓ >200
```
