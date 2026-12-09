# Measured exposure in a mesocosm experiment or a water-sediment study

`meso_exposure()` validates a table of concentrations measured in the
mesocosms or test vessels, with one row per mesocosm, sampling occasion,
substance and compartment, and assigns every sample to the application
that preceded it. The substances can be the applied substance and its
metabolites, and the compartments the water, the sediment or the whole
system, each with its own unit. Its result is the input of
[`fit_dissipation()`](https://stable-uv.github.io/cosmet/reference/fit_dissipation.md),
[`fit_kinetics()`](https://stable-uv.github.io/cosmet/reference/fit_kinetics.md),
[`fit_water_sediment()`](https://stable-uv.github.io/cosmet/reference/fit_water_sediment.md),
[`calc_twa()`](https://stable-uv.github.io/cosmet/reference/calc_twa.md),
[`compare_nominal()`](https://stable-uv.github.io/cosmet/reference/compare_nominal.md),
[`express_noec()`](https://stable-uv.github.io/cosmet/reference/express_noec.md),
[`to_mkin()`](https://stable-uv.github.io/cosmet/reference/to_mkin.md),
[`plot_exposure()`](https://stable-uv.github.io/cosmet/reference/plot_exposure.md)
and
[`plot_mass_balance()`](https://stable-uv.github.io/cosmet/reference/plot_mass_balance.md).

## Usage

``` r
meso_exposure(
  data,
  control,
  applications,
  mesocosm_col = "mesocosm",
  time_col = "time",
  treatment_col = "treatment",
  value_col = "value",
  concentration_col = NULL,
  timing_col = NULL,
  unit = NULL,
  time_unit = "d",
  compartment_col = NULL,
  substance_col = NULL,
  parent = NULL,
  limit_col = NULL,
  lod_col = NULL,
  loq_col = NULL,
  below_limit = NULL
)
```

## Arguments

- data:

  A data frame with one row per mesocosm, sampling occasion, substance
  and compartment. Tibbles are accepted; grouped data frames are not.

- control:

  The level of the treatment column that is the control (character;
  numbers are compared as text, so `"0"` for a column of
  concentrations), or `NULL` for a study without a control (for example
  a laboratory water-sediment study). Controls are kept but left out of
  fits, time-weighted averages and comparisons with the nominal
  concentration.

- applications:

  The applications of the substance (no default). Either a vector with
  their times, on the scale of `time_col`, when all the treatments were
  applied at the same times (a single number for a single application);
  or, when each treatment has its own schedule or doses, a data frame
  with one row per treatment and application and the columns `treatment`
  (a level of the treatment column), `time` and, optionally, `nominal`
  (the nominal concentration that the application adds, in `unit`).
  Without `nominal`, each application adds the nominal concentration of
  its treatment (`concentration_col`). A treatment without rows in the
  data frame (usually the control) has no applications.

- mesocosm_col:

  Name of the column with the mesocosm (or test vessel), or `NULL` when
  the replicates have no identity, as in destructive sampling, where
  each vessel is sampled once: then the values of a treatment, time,
  substance and compartment are replicates 1, 2, ... in the order of the
  rows, and replicate *k* of the water and of the sediment are taken to
  come from the same vessel.

- time_col, value_col:

  Names of the columns with the sampling time (numeric, for example days
  relative to the first application) and the measured value (numeric,
  not negative; `NA` when the sample has no value).

- treatment_col:

  Name of the column with the treatment, or `NULL` for a single
  treatment (named `"treated"`; then `control` must be `NULL`).

- concentration_col:

  Name of the column with the nominal concentration of each mesocosm
  (numeric, zero in the control), or `NULL` (default). It orders the
  treatments, labels the plots and is the reference of the time-weighted
  averages as a percentage of the nominal concentration.

- timing_col:

  Name of a column that says whether the samples taken at an application
  time were taken `"before"` or `"after"` the application (`NA` for
  samples taken at other times), or `NULL` (default). Without it,
  samples taken at an application time count as taken after it, and a
  mesocosm cannot have two samples of a substance and compartment at the
  same time.

- unit:

  Unit of the measured values and nominal concentrations: `NULL`, one
  unit for all the compartments (for example `"µg/L"` or `"% applied"`),
  or one per compartment, named by compartment (for example
  `c(water = "µg/L", sediment = "µg/kg dw")`).

- time_unit:

  Unit of time, used to label rate constants and half-lives (default
  `"d"`).

- compartment_col:

  Name of the column with the compartment of each value (for example
  `"water"`, `"sediment"` or `"total"`), or `NULL` (default) for a
  single compartment, `"water"`.

- substance_col:

  Name of the column with the substance of each value (the applied
  substance and its metabolites), or `NULL` (default) for a single
  substance, named after `value_col`.

- parent:

  The applied substance, a level of `substance_col`; needed when there
  is more than one substance. Without `substance_col` it is the name of
  the single substance.

- limit_col:

  Name of a column that marks the values below a limit: `"<LOD"` (not
  detected: below the limit of detection), `"<LOQ"` (detected, below the
  limit of quantification) or `NA` (or `""`) for a quantified value; or
  `NULL` (default) when no value is marked.

- lod_col, loq_col:

  Names of the columns with the limit of detection and the limit of
  quantification of each sample, in its unit (`NA` where not known), or
  `NULL`. The rows marked `"<LOD"` need the LOD and those marked
  `"<LOQ"` the LOQ (and, with `below_limit = "focus"`, also the LOD when
  they have no measured value).

- below_limit:

  How the values marked in `limit_col` are treated (no default: it must
  be chosen when there are marked values). One of

  - `"focus"`: the rules of FOCUS (2014, section 6.1.4): a value between
    the LOD and the LOQ keeps its measured value, or else takes \\(LOQ +
    LOD) / 2\\; a value below the LOD takes \\LOD / 2\\; the samples
    after the first value below the LOD are omitted, unless a later
    sample is quantified at or above the LOQ;

  - `"half"`: half the limit (\\LOD / 2\\ or \\LOQ / 2\\);

  - `"limit"`: the limit itself (an upper bound);

  - `"zero"`: zero (a lower bound);

  - `"omit"`: the marked values are left out;

  - `"censored"`: the marked values are kept as censored: below the LOD,
    or between the LOD and the LOQ.
    [`fit_kinetics()`](https://stable-uv.github.io/cosmet/reference/fit_kinetics.md)
    uses them as such in its likelihood; the other functions, which need
    a number, leave them out like missing values.

## Value

An object of class `meso_exposure`: a list with

- `data`: one row per sample, ordered by mesocosm, substance,
  compartment, time and timing (before, then after), with columns
  `mesocosm` (character), `treatment` (character), `concentration`
  (nominal; `NA` without `concentration_col`), `time`, `timing`
  (`"before"`, `"after"` or `NA`), `period` (integer: number of the
  application of its treatment that the sample follows, 0 before the
  first one), `application` (time of that application, `NA` in period
  0), `elapsed` (time since that application), `value` (the value used,
  in the unit of its compartment), `value_status` (`"measured"` for a
  positive value, `"zero"`, `"missing"`, `"substituted"` for a marked
  value replaced by a number, `"omitted"` or `"censored"`), `substance`,
  `compartment`, `reported` (the value of `value_col`), `limit`
  (`"<LOD"`, `"<LOQ"` or `NA`), `lod` and `loq`;

- `applications`: one row per treatment and application, with
  `treatment`, `application` (1, 2, ...), `time` and `nominal` (the
  nominal concentration that it adds; `NA` when unknown);

- `design`: one row per mesocosm with its treatment and concentration;

- `settings`: the control, the order of the treatments, the substances,
  the parent, the compartments, the units (one per compartment), the
  treatment of the values below a limit, whether all the treatments
  share the schedule (`shared_schedule`), whether the timing at the
  applications was assumed (`timing_assumed`) and the original column
  names;

- `diagnostics`: counts of measured, zero, missing, substituted, omitted
  and censored values, and of samples of treated mesocosms taken before
  their first application.

## Missing values, zeros and limits

A missing value (`NA`) that is not marked in `limit_col` is a sample
without a usable measurement (not analysed or lost). It is kept, marked
`"missing"` and left out of the fits and averages; it is never replaced.
A zero is kept as given. A value below a limit is replaced, omitted or
kept as censored only as `below_limit` says, and `reported` keeps what
was given. With `"focus"`, the samples after the first non-detect are
looked for in each mesocosm, substance and compartment, in time order;
without `mesocosm_col`, or when each mesocosm is sampled only once
(destructive sampling), in each treatment, substance and compartment,
where a time counts as a non-detect when all its values are below the
LOD.

## Assumptions

The mesocosm is the experimental unit, with a single treatment for the
whole experiment, and every application of a treatment reaches all its
mesocosms at the same time. The values of different compartments can be
added (as in
[`fit_kinetics()`](https://stable-uv.github.io/cosmet/reference/fit_kinetics.md)
with several compartments, or in
[`fit_water_sediment()`](https://stable-uv.github.io/cosmet/reference/fit_water_sediment.md))
only when they share a unit that measures amounts, such as the
percentage of the applied radioactivity.

## References

FOCUS (2014). *Generic guidance for estimating persistence and
degradation kinetics from environmental fate studies on pesticides in EU
registration*, version 1.1 (18 December 2014), section 6.1.4.

## See also

[`fit_dissipation()`](https://stable-uv.github.io/cosmet/reference/fit_dissipation.md),
[`fit_kinetics()`](https://stable-uv.github.io/cosmet/reference/fit_kinetics.md),
[`fit_water_sediment()`](https://stable-uv.github.io/cosmet/reference/fit_water_sediment.md),
[`calc_twa()`](https://stable-uv.github.io/cosmet/reference/calc_twa.md),
[`compare_nominal()`](https://stable-uv.github.io/cosmet/reference/compare_nominal.md),
[`plot_exposure()`](https://stable-uv.github.io/cosmet/reference/plot_exposure.md),
[`plot_mass_balance()`](https://stable-uv.github.io/cosmet/reference/plot_mass_balance.md),
[azoxy_exposure](https://stable-uv.github.io/cosmet/reference/azoxy_exposure.md),
[water_sediment](https://stable-uv.github.io/cosmet/reference/water_sediment.md).

## Examples

``` r
# Two applications, on days 0 and 14, in all the treatments
expo <- subset(azoxy_exposure, habitat == "eutrophic_lake")
e <- meso_exposure(expo, control = "0", applications = c(0, 14),
                   mesocosm_col = "mesocosm", time_col = "day",
                   treatment_col = "concentration",
                   concentration_col = "concentration",
                   value_col = "azoxystrobin", timing_col = "timing",
                   unit = "µg/L")
e
#> <meso_exposure>
#> 12 mesocosms, 63 samples: 54 measured, 0 zero, 9 missing
#> Treatments: 0 [control], 2, 20, 200; unit µg/L
#> Sampling times: 0, 7, 14 (before and after), 21, 56
#> Applications at time 0, 14, each at the nominal concentration of the treatment
head(e$data)
#>   mesocosm treatment concentration time timing period application elapsed
#> 1      M03         2             2    0  after      1           0       0
#> 2      M03         2             2    7   <NA>      1           0       7
#> 3      M03         2             2   14 before      1           0      14
#> 4      M03         2             2   14  after      2          14       0
#> 5      M03         2             2   21   <NA>      2          14       7
#> 6      M03         2             2   56   <NA>      2          14      42
#>       value value_status    substance compartment  reported limit lod loq
#> 1 2.0877802     measured azoxystrobin       water 2.0877802  <NA>  NA  NA
#> 2 1.5587161     measured azoxystrobin       water 1.5587161  <NA>  NA  NA
#> 3 0.8692181     measured azoxystrobin       water 0.8692181  <NA>  NA  NA
#> 4 2.5095196     measured azoxystrobin       water 2.5095196  <NA>  NA  NA
#> 5 1.4827986     measured azoxystrobin       water 1.4827986  <NA>  NA  NA
#> 6 0.4681424     measured azoxystrobin       water 0.4681424  <NA>  NA  NA

# A schedule for each treatment: one pulse of 20 µg/L against four weekly
# pulses of 5 µg/L
schedule <- data.frame(treatment = c("single", rep("weekly", 4)),
                       time = c(0, 0, 7, 14, 21), nominal = c(20, 5, 5, 5, 5))
pulses <- data.frame(
  mesocosm = rep(c("C1", "S1", "S2", "W1", "W2"), each = 4),
  treatment = rep(c("control", "single", "single", "weekly", "weekly"), each = 4),
  time = rep(c(0, 3, 10, 24), 5),
  value = c(rep(NA, 4), 19.1, 14.2, 7.6, 1.9, 20.6, 15.1, 7.1, 1.7,
            4.8, 3.6, 5.7, 7.1, 5.1, 3.8, 5.3, 6.7)
)
p <- meso_exposure(pulses, control = "control", applications = schedule,
                   unit = "µg/L")
p
#> <meso_exposure>
#> 5 mesocosms, 20 samples: 16 measured, 0 zero, 4 missing
#> Treatments: control [control], single, weekly; unit µg/L
#> Sampling times: 0, 3, 10, 24
#> Applications per treatment, time (nominal):
#>   single: 0 (20)
#>   weekly: 0 (5), 7 (5), 14 (5), 21 (5)
#> Samples taken at an application time count as taken after it (no timing column)
p$applications
#>   treatment application time nominal
#> 1    single           1    0      20
#> 2    weekly           1    0       5
#> 3    weekly           2    7       5
#> 4    weekly           3   14       5
#> 5    weekly           4   21       5

# A laboratory water-sediment study: parent and metabolite in water and
# sediment, in % of the applied radioactivity, two vessels per time
ws <- meso_exposure(subset(water_sediment, system == "pond"), control = NULL,
                    applications = 0, mesocosm_col = NULL, time_col = "day",
                    treatment_col = NULL, value_col = "value",
                    substance_col = "substance", compartment_col = "compartment",
                    parent = "parent", unit = "% applied", limit_col = "limit",
                    lod_col = "lod", loq_col = "loq", below_limit = "focus")
ws
#> <meso_exposure>
#> 18 replicate samples, 72 values: 57 measured, 6 zero, 0 missing, 9 substituted
#> Substances: parent [parent], M1
#> Compartments: water, sediment
#> Values below a limit: FOCUS rules (LOD/2, (LOQ + LOD)/2, omitted after the first non-detect)
#> Treatments: treated; unit % applied
#> Sampling times: 0, 0.25, 1, 2, 7, 14, 30, 59, 100
#> Applications at time 0
#> Samples taken at an application time count as taken after it (no timing column)
```
