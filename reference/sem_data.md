# Table of a structural equation model

`sem_data()` puts together the variables of a structural equation model
(SEM) of a mesocosm experiment in a table with one row per sample
(mesocosm and time): the totals of the groups, other measured variables
(such as functional endpoints), the stressors and other covariates. It
handles one stressor or several (for example an insecticide and three
temperature regimes in a factorial design), their interactions, values
of earlier samples (lags) and a grouping for multigroup models. The
responses can be transformed with \\\ln(A x + 1)\\.

## Usage

``` r
sem_data(
  responses,
  exposure = NULL,
  covariates = NULL,
  interactions,
  lags = NULL,
  by = NULL,
  times = NULL,
  A = NULL
)
```

## Arguments

- responses:

  The response variables: the result of
  [`group_totals()`](https://stable-uv.github.io/cosmet/reference/group_totals.md),
  a
  [`meso_data()`](https://stable-uv.github.io/cosmet/reference/meso_data.md)
  object (each taxon or variable becomes a response; its `value` is
  used, not `response`), or a list of them. The names of the variables
  must be syntactically valid names (see
  [`make.names()`](https://rdrr.io/r/base/make.names.html)) and unique.

- exposure:

  The stressors. `NULL` (default): the nominal concentration of the
  design (column `concentration`, which the sources must have). Or a
  table of their values (see *Tables*) with one column per stressor: for
  example the concentration of an insecticide and the temperature regime
  of each treatment, or the time-weighted average concentrations of
  [`calc_twa()`](https://stable-uv.github.io/cosmet/reference/calc_twa.md)
  of each mesocosm.

- covariates:

  `NULL` (default) or a table (see *Tables*) of other variables that
  affect the responses, such as the habitat.

- interactions:

  The products of stressors to add as variables. No default when
  `exposure` has two or more stressors (with one, none): `FALSE` (none:
  the effects of the stressors add up on the scale of the data), `TRUE`
  (the product of each pair of stressors), or a list of character
  vectors, each with the names of two or more columns of `exposure` or
  `covariates` whose interaction is wanted (with the products of all
  their subsets, as `a * b * c` in a formula).

- lags:

  `NULL` (default) or the values of earlier samples of the same mesocosm
  to add as variables: one positive whole number (every response, that
  many samples back), or a named list or vector (names: responses or
  variables of tables by time; values: lags). The variable `x` of the
  previous sample is `x_lag1`.

- by:

  `NULL` (default) or a table (see *Tables*) with one column whose
  values split the samples into groups (for example habitats or periods
  of the experiment) for a multigroup fit (`group` in
  [`fit_sem()`](https://stable-uv.github.io/cosmet/reference/fit_sem.md)).
  It is not a variable of the model.

- times:

  `NULL` (default: all the times) or the sampling times to keep.

- A:

  `NULL` (default: no transformation) or the factor of \\\ln(A x + 1)\\:
  one positive number for all the responses, or a named vector with one
  value per response (`NA`: not transformed). Amador et al. (2024) used
  \\\ln(x + 1)\\, that is `A = 1`.

## Value

An object of class `meso_sem_data`, a list with

- `data`: one row per sample present in all the sources, ordered by
  mesocosm and time, with `mesocosm`, `time`, `treatment`,
  `concentration`, the column of `by`, and the variables;

- `variables`: one row per variable, with its `role` (`"exposure"`,
  `"interaction"`, `"covariate"` or `"response"`), `source` (`"groups"`,
  `"meso_data"`, `"design"`, `"table"`, `"indicator"`, `"product"` or
  `"lag"`), `unit` (of the original values), `A`, `transform`, `of` (the
  column of an indicator, the variables of a product joined by `":"`, or
  the variable of a lag), `level` (of an indicator) and `lag`;

- `settings`: the times, the transformation, the stressors and
  covariates as given (`terms`), the levels of the categorical ones
  (`factors`) and the name of the column of `by`;

- `diagnostics`: the samples left out because a source lacks them
  (`dropped`) and the number of rows with unknown values.

## Tables

`exposure`, `covariates` and `by` are data frames whose rows are found
by one of these keys: `treatment` (one row per treatment of the design),
`mesocosm`, `mesocosm` and `time` (one row per sample), or `time` (one
row per sampling time). The other columns are the variables. Numbers
stay as they are and `TRUE`/`FALSE` become 1 and 0. A column of text or
a factor is categorical: each level but the first becomes an indicator
variable (0 or

1.  named `column_level` (`temperature_heatwave`), so the first level
    (the first value of the column, or the first level of a factor) is
    the reference, for example the ambient temperature.

## Interactions

A product of two stressors is a variable of its own: its effect is what
the combination adds to the sum of their separate effects, on the scale
of the data. With \\\ln(A x + 1)\\, effects that add up on that scale
multiply on the scale of the counts, so the product measures the
departure from multiplicative effects rather than from additive ones
(Schäfer and Piggott 2018). The products are of the values as given (an
indicator times a concentration is the concentration where the indicator
is 1); a categorical stressor gives one product per indicator.
[`sem_scenarios()`](https://stable-uv.github.io/cosmet/reference/sem_scenarios.md)
gives the effect of each combination of stressors.

## Lags

The value of a lag is that of the earlier sample of the same mesocosm in
the order of the sampling times, before `times` keeps some of them; it
is `NA` for the first samples and where the earlier sample is not in
every source. A lag of a response is a response too (the stressors can
affect it) and is transformed as its variable.
[`sem_model()`](https://stable-uv.github.io/cosmet/reference/sem_model.md)
uses lags for paths along the food web with a delay.

## Missing values and zeros

A sample is kept only if every source has it; an unknown value (`NA`)
stays `NA` and
[`fit_sem()`](https://stable-uv.github.io/cosmet/reference/fit_sem.md)
leaves that row out. Zeros are zeros: with `A`, they become 0.

## References

Schäfer RB, Piggott JJ (2018). Advancing understanding and prediction in
multiple stressor research through a mechanistic basis for null models.
*Global Change Biology* 24, 1817–1826.
[doi:10.1111/gcb.14073](https://doi.org/10.1111/gcb.14073)

## See also

[`group_totals()`](https://stable-uv.github.io/cosmet/reference/group_totals.md),
[`sem_model()`](https://stable-uv.github.io/cosmet/reference/sem_model.md),
[`fit_sem()`](https://stable-uv.github.io/cosmet/reference/fit_sem.md),
[`sem_scenarios()`](https://stable-uv.github.io/cosmet/reference/sem_scenarios.md).

## Examples

``` r
communities <- lapply(c(phytoplankton = "phytoplankton", zooplankton = "zooplankton",
                        macroinvertebrates = "macroinvertebrates"), function(cm) {
  meso_data(subset(azoxy, community == cm), mesocosm_col = "tank", time_col = "day",
            treatment_col = "concentration", concentration_col = "concentration",
            value_col = "abundance", control = "0", zero_fill = FALSE)
})
totals <- group_totals(communities, amador2024_groups, measure = "abundance")
functions <- meso_data(azoxy_functions, mesocosm_col = "tank", time_col = "day",
                       treatment_col = "concentration",
                       concentration_col = "concentration", taxon_col = "endpoint",
                       control = "0", zero_fill = FALSE)
lake <- unique(data.frame(mesocosm = azoxy$tank,
                          lake = as.numeric(azoxy$habitat == "eutrophic_lake")))
sd <- sem_data(list(totals, functions), covariates = lake, times = c(7, 21), A = 1)
sd
#> <meso_sem_data>
#> 48 samples (24 mesocosms; times 7, 21)
#> Exposure: concentration
#> Covariates: lake
#> Responses (9): herbivores, detritivores, predators, phytoplankton, microzooplankton, macrozooplankton, decomposition, macrophytes, periphyton
#> Transformation: ln(x + 1)

# Two stressors in a factorial design, one of them with three levels
zoo <- meso_data(subset(multistress, community == "zooplankton"),
                 treatment_col = "treatment", control = "C", zero_fill = FALSE)
stressors <- unique(multistress[c("treatment", "insecticide", "temperature")])
stressors
#>    treatment insecticide temperature
#> 1          I           1     ambient
#> 8          C           0     ambient
#> 15         H           0    heatwave
#> 22        HI           1    heatwave
#> 29        EI           1    elevated
#> 85         E           0    elevated
sd2 <- sem_data(zoo, exposure = stressors, interactions = TRUE, times = 21, A = 1)
sd2$variables[sd2$variables$role != "response", ]
#>                             variable        role    source unit  A transform
#> 1                        insecticide    exposure     table <NA> NA      none
#> 2               temperature_elevated    exposure indicator <NA> NA      none
#> 3               temperature_heatwave    exposure indicator <NA> NA      none
#> 4 insecticide_x_temperature_elevated interaction   product <NA> NA      none
#> 5 insecticide_x_temperature_heatwave interaction   product <NA> NA      none
#>                                 of    level lag
#> 1                             <NA>     <NA>  NA
#> 2                      temperature elevated  NA
#> 3                      temperature heatwave  NA
#> 4 insecticide:temperature_elevated     <NA>  NA
#> 5 insecticide:temperature_heatwave     <NA>  NA
```
