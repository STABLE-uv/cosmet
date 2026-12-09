# A simulated water-sediment study

A laboratory study in the style of OECD Test No. 308, simulated with
known parameters: two water-sediment systems (a river and a pond)
treated once in the water on day 0 and sampled destructively, two
vessels per system and time, on days 0, 0.25, 1, 2, 7, 14, 30, 59 and
100. It gives the amounts of the applied substance (`"parent"`) and of
its metabolite `"M1"` in the water and in the sediment, as percentages
of the applied radioactivity, with values below the limits of detection
and quantification marked.

## Usage

``` r
water_sediment
```

## Format

A data frame with 144 rows (one per system, day, vessel, substance and
compartment) and 10 columns:

- system:

  `"river"` or `"pond"`.

- day:

  Days since the application.

- vessel:

  Test vessel (each sampled once).

- replicate:

  `"A"` or `"B"`.

- substance:

  `"parent"` or `"M1"`.

- compartment:

  `"water"` or `"sediment"`.

- value:

  Amount, % of the applied radioactivity; `NA` for the values below a
  limit. At day 0 the sediment and M1 are recorded as 0.

- limit:

  `"<LOD"`, `"<LOQ"` or `NA` (quantified).

- lod, loq:

  Limits of detection (0.3 %) and quantification (1 %).

## Source

Simulated with `data-raw/water_sediment.R`; released with the package
under the MIT licence.

## Details

The true amounts follow a linear system: the parent degrades in the
water and in the sediment and moves between them (the two-compartment
model of FOCUS 2014, Level P-II, as in
[`fit_water_sediment()`](https://stable-uv.github.io/cosmet/reference/fit_water_sediment.md));
a fraction of what degrades forms M1 in the same compartment, and M1
degrades and moves between the compartments. The parameters (rates per
day) are, for the river and the pond: degradation of the parent in the
water 0.06 and 0.03, in the sediment 0.02 and 0.012; transfer from the
water to the sediment 0.08 and 0.05, and back 0.01 and 0.008; fraction
of the degraded parent forming M1, in the water 0.7 and 0.6, in the
sediment 0.5 and 0.5; degradation of M1 in the water 0.03 and 0.02, in
the sediment 0.015 and 0.01; transfer of M1 from the water to the
sediment 0.04 and 0.03, and back 0.01 and 0.008. The measurement error
is multiplicative (log-normal, standard deviation 0.06 on the log scale)
plus additive (normal, standard deviation 0.3 %).

## See also

[`meso_exposure()`](https://stable-uv.github.io/cosmet/reference/meso_exposure.md),
[`fit_kinetics()`](https://stable-uv.github.io/cosmet/reference/fit_kinetics.md),
[`fit_water_sediment()`](https://stable-uv.github.io/cosmet/reference/fit_water_sediment.md),
[`plot_mass_balance()`](https://stable-uv.github.io/cosmet/reference/plot_mass_balance.md).

## Examples

``` r
head(water_sediment)
#>   system day    vessel replicate substance compartment value limit lod loq
#> 1  river   0 river-0-A         A    parent       water 102.2  <NA> 0.3   1
#> 2  river   0 river-0-A         A    parent    sediment   0.0  <NA> 0.3   1
#> 3  river   0 river-0-A         A        M1       water   0.0  <NA> 0.3   1
#> 4  river   0 river-0-A         A        M1    sediment   0.0  <NA> 0.3   1
#> 5  river   0 river-0-B         B    parent       water  96.8  <NA> 0.3   1
#> 6  river   0 river-0-B         B    parent    sediment   0.0  <NA> 0.3   1
```
