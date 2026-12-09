# Exchange data and fits with mkin

cosmet fits the kinetic models with an analytic solution (the parent
models of
[`fit_kinetics()`](https://stable-uv.github.io/cosmet/reference/fit_kinetics.md),
SFO-SFO with one metabolite, and the water-sediment model of
[`fit_water_sediment()`](https://stable-uv.github.io/cosmet/reference/fit_water_sediment.md)).
For models with more metabolites or compartments, solved as systems of
differential equations, the 'mkin' package is the engine: `to_mkin()`
converts the data of a
[`meso_exposure()`](https://stable-uv.github.io/cosmet/reference/meso_exposure.md)
object into the format of
[`mkin::mkinfit()`](https://pkgdown.jrwb.de/mkin/reference/mkinfit.html),
and `from_mkin()` brings back an mkin fit (endpoints, chi-square errors,
parameters and curves, for printing and for
[`plot_kinetics()`](https://stable-uv.github.io/cosmet/reference/plot_kinetics.md)),
or an mkin dataset as a data frame for
[`meso_exposure()`](https://stable-uv.github.io/cosmet/reference/meso_exposure.md).

## Usage

``` r
to_mkin(
  x,
  substances = NULL,
  compartments = NULL,
  treatment = NULL,
  period = 1,
  compartment_codes = NULL
)

from_mkin(object, data = NULL, compartment_codes = NULL, chi2_threshold = 15)
```

## Arguments

- x:

  A `meso_exposure` object.

- substances, compartments:

  The substances and compartments to convert (default all).

- treatment:

  The treatment to convert; required when `x` has more than one treated
  treatment (mkin fits one dataset at a time). The values of its
  mesocosms are the replicates.

- period:

  The application period (default 1); times are counted from its
  application.

- compartment_codes:

  Short names of the compartments for the names of the mkin variables
  (`substance_code`), named by compartment. Defaults to `w`, `s` and `t`
  for `"water"`, `"sediment"` and `"total"` and to the compartment
  itself otherwise. With a single compartment the variables are named
  after the substances.

- object:

  An mkin fit
  ([`mkin::mkinfit()`](https://pkgdown.jrwb.de/mkin/reference/mkinfit.html)),
  or an mkin dataset (an `mkinds` object or a data frame with columns
  `name`, `time` and `value`).

- data:

  For a fit, the result of `to_mkin()` that was fitted, to name the
  variables back by substance and compartment; or `NULL`.

- chi2_threshold:

  Chi-square error (%) below which a fit is acceptable by that criterion
  (default 15).

## Value

`to_mkin()`: a data frame with columns `name`, `time` and `value`.
`from_mkin()`: for a fit, an object of class `meso_mkin`, a list with
`endpoints` (one row per variable: `variable`, `substance`,
`compartment`, `dt50`, `dt90`, `dt50_back`, `dt50_k1`, `dt50_k2`,
`chi2_err`, `chi2_ok`, `n_par` and `df`), `formation` (`from`, `to`,
`ff`), `parameters`, `fitted`, `curves` and `settings`; for a dataset, a
data frame.

## Details

`to_mkin()` returns the values with a number (measured, zero or
substituted by
[`meso_exposure()`](https://stable-uv.github.io/cosmet/reference/meso_exposure.md));
missing, omitted and censored values are left out, as mkin cannot use
censored values. The names of the mkin variables are made syntactic, and
the attribute `"cosmet"` keeps the substance, compartment, unit and
application of each, so that `from_mkin(fit, data = )` can name them
back.

`from_mkin()` takes the endpoints of
[`mkin::endpoints()`](https://pkgdown.jrwb.de/mkin/reference/endpoints.html),
the chi-square errors of
[`mkin::mkinerrmin()`](https://pkgdown.jrwb.de/mkin/reference/mkinerrmin.html)
(as percentages), the parameters of the summary of the fit
(back-transformed, with the t-tests of mkin) and the fitted curves of
[`mkin::mkinpredict()`](https://pkgdown.jrwb.de/mkin/reference/mkinpredict.html).
Given an mkin dataset (an `mkinds` object or a data frame with columns
`name`, `time` and `value`), it returns a data frame with columns
`substance`, `compartment`, `time`, `replicate` and `value`, splitting
the variable names at the last underscore when what follows is a code of
`compartment_codes`.

## References

Ranke J (2025). mkin: Kinetic Evaluation of Chemical Degradation Data. R
package. <https://CRAN.R-project.org/package=mkin>

## See also

[`fit_kinetics()`](https://stable-uv.github.io/cosmet/reference/fit_kinetics.md),
[`fit_water_sediment()`](https://stable-uv.github.io/cosmet/reference/fit_water_sediment.md),
[`plot_kinetics()`](https://stable-uv.github.io/cosmet/reference/plot_kinetics.md).

## Examples

``` r
ws <- meso_exposure(subset(water_sediment, system == "river"), control = NULL,
                    applications = 0, mesocosm_col = NULL, time_col = "day",
                    treatment_col = NULL, substance_col = "substance",
                    compartment_col = "compartment", parent = "parent",
                    unit = "% applied", limit_col = "limit", lod_col = "lod",
                    loq_col = "loq", below_limit = "focus")
md <- to_mkin(ws)
head(md)
#>       name time value
#> 1 parent_w 0.00 102.2
#> 2 parent_w 0.00  96.8
#> 3 parent_w 0.25 105.3
#> 4 parent_w 0.25  97.6
#> 5 parent_w 1.00  86.7
#> 6 parent_w 1.00  80.4
# Parent and M1, each in water and sediment, with transfer between them
m <- mkin::mkinmod(
  parent_w = mkin::mkinsub("SFO", c("parent_s", "M1_w")),
  parent_s = mkin::mkinsub("SFO", c("parent_w", "M1_s")),
  M1_w = mkin::mkinsub("SFO", "M1_s"),
  M1_s = mkin::mkinsub("SFO", "M1_w"), quiet = TRUE
)
# mkin leaves out values of zero (here, the start of the sediment and M1)
f <- mkin::mkinfit(m, md[md$value > 0, ], quiet = TRUE)
res <- from_mkin(f, data = md)
res
#> <meso_mkin>
#> mkin fit of 4 variables (parent_w, parent_s, M1_w, M1_s); treatment treated, period 1
#>  variable substance compartment DT50 (d) DT90 (d) chi2 err %
#>  parent_w parent    water       5.15     17.1     4.57      
#>  parent_s parent    sediment    24.2     80.3     2.63      
#>  M1_w     M1        water       11       36.5     2.89      
#>  M1_s     M1        sediment    28.1     93.4     3.24      
#> 
#> Formation fractions:
#>   parent_w -> parent_s: 0.577
#>   parent_w -> M1_w: 0.304
#>   parent_s -> parent_w: 0.29
#>   parent_s -> M1_s: 0.2
#>   M1_w -> M1_s: 0.796
#>   M1_s -> M1_w: 0.319

# An mkin dataset as a data frame for meso_exposure()
head(from_mkin(mkin::test_data_from_UBA_2014[[1]]))
#>   substance compartment time replicate value
#> 1    parent       water    0         1  98.0
#> 2    parent       water    0         2  95.1
#> 3    parent       water    2         1  45.1
#> 4    parent       water    2         2  35.4
#> 5    parent       water    8         1   2.4
#> 6    parent       water    8         2  15.1
```
