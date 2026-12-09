# Mesocosm experiment data

`meso_data()` validates a long table of a mesocosm (or microcosm)
experiment, with one row per mesocosm, sampling time and taxon (or any
other measured variable), and keeps it with the design and the decisions
that the analyses need. Every other function of the package takes its
result.

## Usage

``` r
meso_data(
  data,
  control,
  zero_fill,
  mesocosm_col = "mesocosm",
  time_col = "time",
  treatment_col = "treatment",
  taxon_col = "taxon",
  value_col = "value",
  concentration_col = NULL,
  samples = NULL,
  unit = NULL,
  concentration_unit = NULL,
  applications = NULL
)
```

## Arguments

- data:

  A data frame with one row per mesocosm, sampling time and taxon.
  Tibbles are accepted; grouped data frames are not.

- control:

  The level of the treatment column that is the control (character;
  numbers are compared as text, so `"0"` for a column of
  concentrations).

- zero_fill:

  `TRUE` or `FALSE`, no default. With `TRUE`, a taxon without a row in
  an analysed sample was looked for and not found: it becomes an
  observed zero (`value_status = "zero_filled"`). With `FALSE`, it is
  unknown (`NA`, `value_status = "not_recorded"`). Use `TRUE` for
  community counts stored as presences only; use `FALSE` for variables
  other than abundances, or when absences are not known. With complete
  tables (every taxon in every sample) both give the same result.

- mesocosm_col, time_col, treatment_col, taxon_col, value_col:

  Names of the columns with the experimental unit, the sampling time
  (numeric, for example days relative to the first application), the
  treatment, the taxon or variable, and the measured value (numeric;
  `NA` for an unknown value).

- concentration_col:

  Name of the column with the nominal concentration assigned to each
  mesocosm (numeric, non-negative, zero in the control), or `NULL`
  (default) if there is none. Williams' test and NOECs need it.

- samples:

  `NULL` (default) or a data frame with the columns `mesocosm_col` and
  `time_col` listing every sample that was analysed, including those in
  which nothing was found. Without it, the analysed samples are those
  with at least one row in `data`.

- unit:

  Unit of `value` (for example `"individuals/L"`), or `NULL`. Used to
  label results and to convert abundance thresholds; see
  [`amador2024_criteria()`](https://stable-uv.github.io/cosmet/reference/noec_criteria.md).

- concentration_unit:

  Unit of the concentrations (for example `"ug/L"`), or `NULL`. Used in
  labels.

- applications:

  Times of the applications of the chemical, on the scale of `time_col`,
  or `NULL`. Used in plots.

## Value

An object of class `meso_data`: a list with

- `data`: a data frame with one row per analysed sample and taxon,
  ordered by mesocosm, time and taxon (C-locale order for text), with
  columns `mesocosm` (character), `time` (numeric), `treatment`
  (character), `concentration` (numeric, `NA` without
  `concentration_col`), `taxon` (character), `value` (numeric, in
  `unit`), `response` (numeric, the scale of the analyses: `value` until
  [`transform_response()`](https://stable-uv.github.io/cosmet/reference/transform_response.md)
  is applied) and `value_status` (`"recorded"`, `"missing"` for a
  recorded `NA`, `"zero_filled"` or `"not_recorded"`);

- `design`: one row per mesocosm with its treatment and concentration;

- `samples`: one row per analysed sample (mesocosm and time);

- `settings`: the control, the order of the treatments, `zero_fill`,
  units, application times, the transformation and the original column
  names;

- `diagnostics`: counts of zero-filled, missing and not recorded values.

## Missing values and zeros

A recorded zero is an observed absence. A recorded `NA` stays unknown
and is never replaced by zero. A taxon without a row in an analysed
sample is a zero only with `zero_fill = TRUE`. A mesocosm that was not
sampled at a time is not filled at all: it is absent from `data` and
listed by
[`check_design()`](https://stable-uv.github.io/cosmet/reference/check_design.md).

## Assumptions

The mesocosm is the experimental unit: each one has a single treatment
and concentration for the whole experiment. Values of a taxon are
comparable between samples (same sampling effort and unit).

## See also

[`check_design()`](https://stable-uv.github.io/cosmet/reference/check_design.md),
[`transform_response()`](https://stable-uv.github.io/cosmet/reference/transform_response.md),
[`test_control()`](https://stable-uv.github.io/cosmet/reference/test_control.md).

## Examples

``` r
counts <- data.frame(
  mesocosm = rep(c("C1", "C2", "T1", "T2"), each = 2),
  time = 7,
  treatment = rep(c("control", "control", "high", "high"), each = 2),
  taxon = rep(c("Cloeon", "Chironomini"), 4),
  value = c(10, 4, 12, 6, 2, 5, 0, 7)
)
d <- meso_data(counts, control = "control", zero_fill = TRUE)
d
#> <meso_data>
#> 4 mesocosms, 1 sampling time(s), 2 taxa or variables, 8 values
#> Treatments: control, high; control: control
#> Times: 7
#> Unit: not given
#> Analysis scale: untransformed values
#> Values: 8 recorded, 0 zero-filled, 0 missing, 0 not recorded
```
