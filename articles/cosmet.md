# Analysing a mesocosm experiment with cosmet

This vignette goes through the classic analysis of an aquatic mesocosm
experiment with a chemical: the effects on each population, summarised
as no observed effect concentrations (NOEC) with their minimum
detectable differences (MDD), and the effects on the community, with
principal response curves (PRC), and the measured exposure, with
dissipation rates and time-weighted average concentrations. It points
out every decision that changes the results and the argument that
controls it.

``` r

library(cosmet)
```

## The data

`azoxy` holds the counts of the experiment of Amador et al. (2024): 24
outdoor mesocosms with the communities of two habitats of the Albufera
Natural Park, a eutrophic lake and a water spring, exposed to the
fungicide azoxystrobin (controls and 2, 20 and 200 µg/L, applied on days
0 and 14, three mesocosms each), sampled 7 days before the first
application and 7, 21, 35 and 56 days after it. Each habitat is a
separate experiment; here we use the macroinvertebrates of the eutrophic
lake, counted as the individuals caught in two traps per mesocosm and
date.

``` r

macro <- subset(azoxy, community == "macroinvertebrates" & habitat == "eutrophic_lake")
head(macro[macro$abundance > 0, ])
#>           habitat  tank concentration day          community
#> 2  eutrophic_lake W-0-1             0  -7 macroinvertebrates
#> 4  eutrophic_lake W-0-1             0  -7 macroinvertebrates
#> 7  eutrophic_lake W-0-1             0  -7 macroinvertebrates
#> 12 eutrophic_lake W-0-1             0  -7 macroinvertebrates
#> 20 eutrophic_lake W-0-1             0  -7 macroinvertebrates
#> 22 eutrophic_lake W-0-1             0  -7 macroinvertebrates
#>                       taxon abundance               unit
#> 2                  Caenidae         1 individuals/sample
#> 4               Chironomini         1 individuals/sample
#> 7  Colymbetes fuscus larvae         1 individuals/sample
#> 12 Dytiscidae (small larva)         4 individuals/sample
#> 20            Lumbriculidae         8 individuals/sample
#> 22               Micronecta         1 individuals/sample
```

## A validated experiment

[`meso_data()`](https://stable-uv.github.io/cosmet/reference/meso_data.md)
takes one row per mesocosm, time and taxon. The treatment here is the
concentration itself; the control is the level `"0"`.

``` r

d <- meso_data(
  macro,
  mesocosm_col = "tank", time_col = "day", treatment_col = "concentration",
  concentration_col = "concentration", taxon_col = "taxon", value_col = "abundance",
  control = "0", zero_fill = FALSE, unit = "individuals/sample",
  concentration_unit = "µg/L", applications = c(0, 14)
)
d
#> <meso_data>
#> 12 mesocosms, 5 sampling time(s), 29 taxa or variables, 1740 values
#> Treatments: 0 µg/L, 2 µg/L, 20 µg/L, 200 µg/L; control: 0
#> Times: -7, 7, 21, 35, 56
#> Applications at: 0, 14
#> Unit: individuals/sample
#> Analysis scale: untransformed values
#> Values: 1740 recorded, 0 zero-filled, 0 missing, 0 not recorded
check_design(d)
#> <meso_design_check>
#> Replicates (mesocosms sampled) per treatment and time:
#>  treatment concentration -7 7 21 35 56
#>          0             0  3 3  3  3  3
#>          2             2  3 3  3  3  3
#>         20            20  3 3  3  3  3
#>        200           200  3 3  3  3  3
#> 
#> Values: 1740 recorded, 0 zero-filled, 0 missing, 0 not recorded
#> No problems found.
```

`zero_fill` has no default because it is a decision about the data.
These tables already have a zero for every taxon looked for and not
found, so nothing needs filling. Tables that store only the taxa found
need `zero_fill = TRUE`, and, if some sample had no taxa at all, the
list of analysed samples in `samples`; a mesocosm that was not sampled
is never filled with zeros. Recorded `NA` values stay unknown.

## Which taxa can be evaluated

[`taxon_eligibility()`](https://stable-uv.github.io/cosmet/reference/taxon_eligibility.md)
summarises each taxon in the controls only, so that a taxon is not
discarded because it declined in the treatments.

``` r

elig <- taxon_eligibility(d, min_control_mean = 3)
elig[order(-elig$control_mean), c("taxon", "control_mean", "control_frequency", "eligible")][1:8, ]
#>                       taxon control_mean control_frequency eligible
#> 25           Physella Acuta   254.800000         1.0000000     TRUE
#> 4               Chironomini    45.733333         1.0000000     TRUE
#> 22               Micronecta    34.466667         0.8666667     TRUE
#> 2                  Caenidae     7.000000         0.8000000     TRUE
#> 24           Orthocladineae     3.533333         0.6666667     TRUE
#> 5                    Cloeon     2.666667         0.3333333    FALSE
#> 7  Colymbetes fuscus larvae     2.666667         0.5333333    FALSE
#> 12 Dytiscidae (small larva)     2.533333         0.6666667    FALSE
```

The tests below use all taxa; `taxa = elig$taxon[elig$eligible]` would
restrict them.

## The scale of the analyses

Counts are analysed as $`\ln(A x + 1)`$. Amador et al. (2024) used
$`A = 2`$ for macroinvertebrates (33.3 for phytoplankton and 10 for
zooplankton, also in `amador2024_thresholds`). The original counts stay
in `value`.

``` r

d <- transform_response(d, A = 2)
```

## Population effects: Williams’ test

[`test_control()`](https://stable-uv.github.io/cosmet/reference/test_control.md)
compares every concentration with the control for each taxon and date.
Williams’ test assumes a monotonic response and starts at the highest
concentration, stopping at the first non-significant one. Both
directions are tested (`direction = "both"`, p-values doubled), at
`alpha = 0.05`.

``` r

tw <- test_control(d, method = "williams")
tw
#> <meso_test> Williams' test, direction: both, alpha = 0.05
#> Scale: ln(2 x + 1); 145 taxa x times
#> Steps: variance and isotonic means of all groups; null distribution: 99,999 simulated draws, seed 123
#> Status of the taxa x times: ok 77, absent 68
#> Taxa x times with a significant difference from the control: 11
```

Two options of the step-down procedure give different NOECs. With
`step_variance = "all"` (default) every step uses the variance and the
isotonic means of all groups, as Williams (1971, 1972); with
`"reduced"`, each step re-analyses the control and the doses up to the
one tested, as the original analysis script of the authors. The null
distribution of the statistic is simulated (`n_sim` draws) with a fixed
seed, so results are reproducible; the global random number stream is
not changed.

## NOECs and consistent effects

[`derive_noec()`](https://stable-uv.github.io/cosmet/reference/derive_noec.md)
turns the tests into NOECs and LOECs. With
[`amador2024_criteria()`](https://stable-uv.github.io/cosmet/reference/noec_criteria.md)
it also applies the four criteria of Amador et al. (2024) for a
consistent, treatment-related effect: (a) a significant effect in a
single direction; (b) enough abundance, here at least 3 individuals per
sample in the control mean for decreases; (c) means on the original
scale that follow the direction of the effect; (d) no effect in the same
direction before the application (`pre_times`).

``` r

noec <- derive_noec(tw, pre_times = -7, criteria = amador2024_criteria("macroinvertebrates"))
noec
#> <meso_noec> from Williams' test (direction: both, alpha = 0.05)
#> Criteria: Amador et al. (2024): macroinvertebrates
#> Status: ok 77, absent 68
#> Effects detected: 11; selected: 4
#> Selected NOECs (concentration unit of the data):
#>                      taxon   -7    7   21   35   56
#>                Chironomini <NA> <NA> <NA> <NA>  20↓
#>  Colymbetes fuscus (adult) <NA> <NA> <NA>   2↓ <NA>
#>   Colymbetes fuscus larvae <NA> <NA> <NA> <NA>   2↓
#>                 Micronecta <NA> <NA>  20↓ <NA> <NA>
```

The full table keeps every taxon and date with its status and criteria,
so that every exclusion can be checked:

``` r

res <- as.data.frame(noec)
res[res$crit_a %in% TRUE, c("taxon", "time", "direction", "noec_label", "crit_b", "crit_c",
                            "crit_d", "selected")]
#>                         taxon time direction noec_label crit_b crit_c crit_d
#> 8                    Caenidae   21  decrease          2   TRUE  FALSE   TRUE
#> 10                   Caenidae   56  decrease         20   TRUE  FALSE   TRUE
#> 20                Chironomini   56  decrease         20   TRUE   TRUE   TRUE
#> 29  Colymbetes fuscus (adult)   35  decrease          2   TRUE   TRUE   TRUE
#> 30  Colymbetes fuscus (adult)   56  decrease         20  FALSE   TRUE   TRUE
#> 35   Colymbetes fuscus larvae   56  decrease          2   TRUE   TRUE   TRUE
#> 87                Hydracarina    7  increase         20  FALSE   TRUE   TRUE
#> 96              Lumbriculidae   -7  decrease         20   TRUE  FALSE     NA
#> 108                Micronecta   21  decrease         20   TRUE   TRUE   TRUE
#> 109                Micronecta   35  decrease         20   TRUE  FALSE   TRUE
#> 119            Orthocladineae   35  decrease         20  FALSE  FALSE   TRUE
#>     selected
#> 8      FALSE
#> 10     FALSE
#> 20      TRUE
#> 29      TRUE
#> 30     FALSE
#> 35      TRUE
#> 87     FALSE
#> 96     FALSE
#> 108     TRUE
#> 109    FALSE
#> 119    FALSE
```

[`noec_table()`](https://stable-uv.github.io/cosmet/reference/noec_table.md)
lays the NOECs out for a report (arrows mark the direction):

``` r

noec_table(noec, selected = TRUE)
#>                       taxon   -7    7   21   35   56
#> 1               Chironomini <NA> <NA> <NA> <NA>  20↓
#> 2 Colymbetes fuscus (adult) <NA> <NA> <NA>   2↓ <NA>
#> 3  Colymbetes fuscus larvae <NA> <NA> <NA> <NA>   2↓
#> 4                Micronecta <NA> <NA>  20↓ <NA> <NA>
```

``` r

plot_noec(noec, xlab = "Day")
```

![](cosmet_files/figure-html/unnamed-chunk-11-1.png)

The plots colour the treatments, the NOECs and the MDD classes with a
colour map of ‘viridisLite’, `"viridis"` by default. `palette` chooses
another (for example `"cividis"` or `"mako"`), and
`options(cosmet.palette = "mako")` changes it for all the plots of the
session.

The thresholds of criterion b carry their units: those of phytoplankton
are in cells/mL and are converted if the data are in cells/L;
incompatible units are an error.

When the data mix communities with different thresholds, criterion b
takes one per taxon. In Amador et al. (2024) the rotifers
(microzooplankton) need 10 individuals/L and the cladocerans and
copepods (macrozooplankton) 3; with the community of each taxon,
[`amador2024_criteria()`](https://stable-uv.github.io/cosmet/reference/noec_criteria.md)
applies both in a single call
([`noec_criteria()`](https://stable-uv.github.io/cosmet/reference/noec_criteria.md)
takes a minimum per taxon in the same way). Every taxon of the data
needs a threshold: the example assigns the rotifers and the crustaceans
and leaves out the other taxa (*Hydra*, *Vorticella* and the ostracods).

``` r

zoo <- subset(azoxy, community == "zooplankton" & habitat == "eutrophic_lake")
rotifers <- c("Brachionus angularis", "Brachionus havanensis", "Cephalodella", "Colurella",
              "Euchlanis", "Filinia", "Hexarthra", "Keratella", "Lecane luna",
              "Lecane lunaris", "Lepadella", "Macrochaetus", "Polyarthra", "Synchaeta",
              "Testudinella", "Trichocerca")
crustaceans <- c("Bosmina_sp", "Calanoida", "Ceriodaphnia_sp", "Chidorus_sp", "Ciclopoida",
                 "Coronatella_sp", "Daphnia_sp", "Diaphanosoma", "Kurzia_sp", "Leidigia_sp",
                 "Macrothrix_sp", "Nauplii", "Pleuroxus_sp", "Scapholeberis_sp",
                 "Simocephalus_sp")
groups <- c(stats::setNames(rep("microzooplankton", length(rotifers)), rotifers),
            stats::setNames(rep("macrozooplankton", length(crustaceans)), crustaceans))
dz <- meso_data(zoo[zoo$taxon %in% names(groups), ], control = "0", zero_fill = FALSE,
                mesocosm_col = "tank", time_col = "day", treatment_col = "concentration",
                concentration_col = "concentration", value_col = "abundance",
                unit = "individuals/L", concentration_unit = "µg/L")
dz <- transform_response(dz, A = 10)
crit_zoo <- amador2024_criteria(groups)
crit_zoo
#> <cosmet_criteria> Amador et al. (2024): microzooplankton and macrozooplankton
#> a. significant effect in a single direction
#> b. minimum abundance: 10 individuals/L for microzooplankton (16 taxa) and 3 for macrozooplankton (15 taxa)
#> c. monotonic means: yes (tolerance 0)
#> d. no effect before the application: yes
noec_zoo <- derive_noec(test_control(dz, method = "williams"), pre_times = -7,
                        criteria = crit_zoo)
noec_table(noec_zoo, selected = TRUE)
#>             taxon   -7    7   21  35   56
#> 1 Ceriodaphnia_sp <NA> <NA>  20↓ 20↓ <NA>
#> 2      Polyarthra <NA> <NA> <NA> 20↑ <NA>
```

Dunnett’s test does not assume a monotonic response; a significant
concentration with a non-significant one above it is flagged in the
column `consistent`:

``` r

td <- test_control(d, method = "dunnett")
nd <- derive_noec(td, pre_times = -7)
noec_table(nd, selected = TRUE)
#>                       taxon   -7    7   21   35   56
#> 1                  Caenidae <NA> <NA>   2↓ <NA> <NA>
#> 2                    Cloeon <NA> <NA> <NA>  <2↓ <NA>
#> 3 Colymbetes fuscus (adult) <NA> <NA> <NA> <NA>  20↓
#> 4  Colymbetes fuscus larvae <NA> <NA> <NA> <NA>   2↓
```

## Minimum detectable differences

A non-significant result is not proof that there is no effect.
[`calc_mdd()`](https://stable-uv.github.io/cosmet/reference/calc_mdd.md)
gives the minimum detectable difference of the same test (Brock et
al. 2015, eq. 2): the critical value times the standard error of the
difference, back-transformed to a percentage of the control (eq. 5 and
6) and classified (Table 1: class 0 above 100 %, class IV below 50 %).

``` r

mdd <- calc_mdd(tw)
mdd[mdd$concentration == 200 & mdd$time == 56 & !is.na(mdd$mdd_pct),
    c("taxon", "control_value", "effect_pct", "mdd_pct", "mdd_class")]
#>                         taxon control_value effect_pct   mdd_pct mdd_class
#> 15                 Anisoptera     1.1355332  -80.52679 126.79815         0
#> 30                   Caenidae    15.5443108  -85.43269  82.65584        II
#> 60                Chironomini   133.1512871  -87.04420  85.51850        II
#> 75                     Cloeon     2.5678962 -100.00000 112.59202         0
#> 90  Colymbetes fuscus (adult)     1.0000000 -100.00000  88.43059        II
#> 105  Colymbetes fuscus larvae     9.3549907 -100.00000  84.68090        II
#> 150      Dugastella valentina     0.9219335 -100.00000 128.66445         0
#> 180  Dytiscidae (small larva)     1.4895286  -58.91384 116.40135         0
#> 225     Eretes griseus larvae     0.4564656 -100.00000 140.84583         0
#> 285      Hydroglyphus geminus     1.0000000  715.51664 133.63713         0
#> 330                Micronecta    69.2345131  -89.99532  94.66975         I
#> 360            Orthocladineae     3.9668344 -100.00000 104.38449         0
#> 375            Physella Acuta   204.9616613  -47.18926  58.51026       III
```

This MDD has no power term: a true difference equal to it is detected
about half of the time. The estimated effect and its interval
(`difference`, `lower`, `upper`) are returned with it, because, as Mair
et al. (2020) argue, the interval is the better guide to how large an
undetected effect could be.

``` r

plot_mdd(mdd, xlab = "Day")
```

![](cosmet_files/figure-html/unnamed-chunk-15-1.png)

## Community effects: principal response curves

[`fit_prc()`](https://stable-uv.github.io/cosmet/reference/fit_prc.md)
fits the PRC of van den Brink and ter Braak (1999) with
[`vegan::prc()`](https://vegandevs.github.io/vegan/reference/prc.html).
The sign of the axis is arbitrary; by default it is set so that the
highest concentration goes down.

``` r

prc <- fit_prc(d)
prc
#> <meso_prc> principal response curves
#> 60 samples, 29 taxa; scale: ln(2 x + 1); scaling: symmetric
#> Variance explained by time: 26.9%, by treatment: 27.7%
#> First axis: 34.7% of the treatment variance (9.6% of the total)
#> Taxa with the largest weights:
#>                      taxon     bk
#>                 Micronecta  1.717
#>                   Caenidae  1.466
#>             Orthocladineae  1.340
#>                Chironomini  1.093
#>   Colymbetes fuscus larvae  0.716
#>                     Cloeon  0.586
#>  Colymbetes fuscus (adult)  0.511
#>       Hydroglyphus geminus -0.388
```

[`test_prc()`](https://stable-uv.github.io/cosmet/reference/test_prc.md)
tests the first axis by permuting the complete time series of the
mesocosms, and each date with a redundancy analysis:

``` r

test_prc(prc, n_perm = 499)
#> <meso_prc_test>
#> First PRC axis: F = 8.473, p = 0.002 (499 permutations of whole time series)
#> Tests by time (RDA on treatment):
#>  time  n r_squared adj_r_squared    F p_value n_perm
#>    -7 12     0.346        0.1006 1.41   0.104    499
#>     7 12     0.306        0.0455 1.17   0.268    499
#>    21 12     0.363        0.1246 1.52   0.082    499
#>    35 12     0.455        0.2508 2.23   0.004    499
#>    56 12     0.425        0.2090 1.97   0.004    499
```

``` r

plot_prc(prc, xlab = "Day")
```

![](cosmet_files/figure-html/unnamed-chunk-18-1.png)

Taxa with positive weights follow the curves (they decline where the
curve goes down); taxa with negative weights go the opposite way.

## Community NOECs

[`community_noec()`](https://stable-uv.github.io/cosmet/reference/community_noec.md)
applies Williams’ test to the scores of the first axis of a principal
component analysis of each date, as Amador et al. (2024). The direction
of a principal component is arbitrary, so the table shows no arrows.

``` r

cn <- community_noec(d, pre_times = -7)
noec_table(cn)
#>   taxon -7    7 21 35 56
#> 1   PC1 20 >200 20 20  2
cn$pca
#>   time  n  pc1_pct status
#> 1   -7 12 28.61388     ok
#> 2    7 12 31.32207     ok
#> 3   21 12 30.61154     ok
#> 4   35 12 30.01399     ok
#> 5   56 12 34.85277     ok
```

## The measured exposure

The concentrations above are nominal. `azoxy_exposure` holds the
azoxystrobin measured in the same mesocosms on days 0, 7, 14 (before and
after the second application), 21 and 56.
[`meso_exposure()`](https://stable-uv.github.io/cosmet/reference/meso_exposure.md)
validates them and assigns every sample to the application it follows;
the column `timing` says which samples of day 14 were taken before the
second application and which after it. Values reported as not detected
or below 0.1 µg/L, and the lost sample, are `NA`: they are kept, marked
as missing and never replaced.

``` r

expo <- subset(azoxy_exposure, habitat == "eutrophic_lake")
e <- meso_exposure(expo, control = "0", applications = c(0, 14),
                   mesocosm_col = "mesocosm", time_col = "day",
                   treatment_col = "concentration", concentration_col = "concentration",
                   value_col = "azoxystrobin", timing_col = "timing", unit = "µg/L")
e
#> <meso_exposure>
#> 12 mesocosms, 63 samples: 54 measured, 0 zero, 9 missing
#> Treatments: 0 [control], 2, 20, 200; unit µg/L
#> Sampling times: 0, 7, 14 (before and after), 21, 56
#> Applications at time 0, 14, each at the nominal concentration of the treatment
```

[`fit_dissipation()`](https://stable-uv.github.io/cosmet/reference/fit_dissipation.md)
fits first-order dissipation after each application. By default it
regresses ln C on the time since the application, with one rate constant
per application (`k_by = "period"`) and one fit per treatment
(`by = "treatment"`). `method = "nonlinear"` fits the untransformed
concentrations, as FOCUS (2014) recommends, and `k_by = "series"` one
rate constant for both applications.

``` r

dis <- fit_dissipation(e)
dis
#> <meso_dissipation>
#> First-order dissipation: log-linear regression of ln C; one rate constant per application; one fit per treatment
#> 95% confidence intervals (Wald, parameter uncertainty only; those of k in $estimates); k per d, DT50 and DT90 in d
#>  treatment period n C0 (% nominal) k      DT50 DT50 CI      DT90 status
#>  2 µg/L    1      9 2 (100%)       0.0582 11.9 [10.2, 14.3] 39.6 ok    
#>  2 µg/L    2      9 2.4 (120%)     0.0392 17.7 [14.6, 22.3] 58.7 ok    
#>  20 µg/L   1      9 20 (100%)      0.075  9.24 [7.46, 12.2] 30.7 ok    
#>  20 µg/L   2      9 20.4 (102%)    0.0546 12.7 [10.6, 15.7] 42.2 ok    
#>  200 µg/L  1      9 198 (99%)      0.0764 9.07 [7.41, 11.7] 30.1 ok    
#>  200 µg/L  2      9 217 (108%)     0.0618 11.2 [8.96, 15]   37.3 ok
```

In this experiment the rate constant was lower after the second
application in the three treatments; a single rate constant for both
applications would hide it.

[`calc_twa()`](https://stable-uv.github.io/cosmet/reference/calc_twa.md)
gives time-weighted average concentrations over windows that start at
the first application, from the measured concentrations (trapezoidal
rule, with a jump at the second application) or from the fitted curves:

``` r

twa <- calc_twa(e, windows = c(7, 14, 21, 56))
twa_model <- calc_twa(e, windows = c(7, 14, 21, 56), method = "model", fit = dis)
data.frame(twa[c("treatment", "window")], trapezoid = twa$twa, model = twa_model$twa)
#>    treatment window  trapezoid      model
#> 1          2      7   1.674281   1.641576
#> 2          2     14   1.400198   1.366948
#> 3          2     21   1.645078   1.612059
#> 4          2     56   1.295334   1.225539
#> 5         20      7  16.020235  15.560457
#> 6         20     14  12.699558  12.383336
#> 7         20     21  14.212555  13.911325
#> 8         20     56  10.456149   9.098205
#> 9        200      7 158.180481 152.951372
#> 10       200     14 127.552992 121.259350
#> 11       200     21 145.265605 139.451953
#> 12       200     56 102.312510  88.254152
```

When the concentration declines exponentially, the straight line between
two samples lies above the curve, so the trapezoidal averages tend to be
larger, more so over the 35 days between days 21 and 56.

``` r

plot_exposure(e, fit = dis, xlab = "Day")
```

![](cosmet_files/figure-html/unnamed-chunk-23-1.png)

The dotted line marks the nominal concentration of each treatment.
[`compare_nominal()`](https://stable-uv.github.io/cosmet/reference/compare_nominal.md)
compares the concentration measured right after each application with
the nominal concentration that the application adds:

``` r

cn <- compare_nominal(e)
cn[c("treatment", "application", "before", "after", "pct_nominal", "pct_added", "status")]
#>   treatment application     before      after pct_nominal pct_added    status
#> 1         2           1         NA   1.965941    98.29703        NA no_before
#> 2         2           2  0.8696116   2.582520   129.12602  85.64544        ok
#> 3        20           1         NA  20.398624   101.99312        NA no_before
#> 4        20           2  7.1159191  20.262207   101.31104  65.73144        ok
#> 5       200           1         NA 187.071948    93.53597        NA no_before
#> 6       200           2 64.5619910 226.727415   113.36371  81.08271        ok
```

After the first application the measured concentrations were, on
average, 98 % of the nominal ones (`pct_nominal`). After the second,
they exceeded the nominal concentrations because of what remained of the
first application, although the second application itself added less
than its nominal concentration (`pct_added`, which needs the sample
taken right before it; there is none before the first application).
[`fit_dissipation()`](https://stable-uv.github.io/cosmet/reference/fit_dissipation.md)
gives the fitted initial concentrations as a percentage of the nominal
one (`c0_pct_nominal`), and
[`calc_twa()`](https://stable-uv.github.io/cosmet/reference/calc_twa.md)
the time-weighted averages (`twa_pct_nominal`, relative to the nominal
concentration of the treatment).

### A schedule for each treatment

A single application is `applications = 0` (or its time). When the
treatments differ in the number, the timing or the dose of the
applications, `applications` takes a data frame with one row per
treatment and application, with its time and the nominal concentration
that it adds. In this simulated example, one treatment receives a single
pulse of 20 µg/L and another four weekly pulses of 5 µg/L:

``` r

schedule <- data.frame(treatment = c("single", rep("weekly", 4)),
                       time = c(0, 0, 7, 14, 21), nominal = c(20, 5, 5, 5, 5))
# Concentrations that add up the doses and halve every 7 days, with a
# measurement error of about 5 %
conc_at <- function(treatment, time) {
  s <- schedule[schedule$treatment == treatment & schedule$time <= time, ]
  sum(s$nominal * exp(-log(2) / 7 * (time - s$time)))
}
set.seed(1)
pulses <- expand.grid(time = c(0, 3, 7, 10, 14, 17, 21, 24, 28),
                      mesocosm = c("C1", "C2", "S1", "S2", "W1", "W2"),
                      stringsAsFactors = FALSE)
pulses$treatment <- c(C = "control", S = "single", W = "weekly")[substr(pulses$mesocosm, 1, 1)]
pulses$nominal <- c(control = 0, single = 20, weekly = 5)[pulses$treatment]
pulses$value <- mapply(conc_at, pulses$treatment, pulses$time) *
  exp(rnorm(nrow(pulses), sd = 0.05))
pulses$value[pulses$treatment == "control"] <- NA

p <- meso_exposure(pulses, control = "control", applications = schedule,
                   concentration_col = "nominal", unit = "µg/L")
p
#> <meso_exposure>
#> 6 mesocosms, 54 samples: 36 measured, 0 zero, 18 missing
#> Treatments: control (0) [control], weekly (5), single (20); unit µg/L
#> Sampling times: 0, 3, 7, 10, 14, 17, 21, 24, 28
#> Applications per treatment, time (nominal):
#>   weekly: 0 (5), 7 (5), 14 (5), 21 (5)
#>   single: 0 (20)
#> Samples taken at an application time count as taken after it (no timing column)
dis_p <- fit_dissipation(p, k_by = "series")
dis_p
#> <meso_dissipation>
#> First-order dissipation: log-linear regression of ln C; one rate constant for all the applications; one fit per treatment
#> 95% confidence intervals (Wald, parameter uncertainty only; those of k in $estimates); k per d, DT50 and DT90 in d
#>  treatment        period n  C0 (% nominal) k     DT50 DT50 CI      DT90 status
#>  weekly (5 µg/L)  1       4 4.99 (100%)    0.104 6.66 [6.23, 7.15] 22.1 ok    
#>  weekly (5 µg/L)  2       4 7.8 (156%)     0.104 6.66 [6.23, 7.15] 22.1 ok    
#>  weekly (5 µg/L)  3       4 8.91 (178%)    0.104 6.66 [6.23, 7.15] 22.1 ok    
#>  weekly (5 µg/L)  4       6 9.47 (189%)    0.104 6.66 [6.23, 7.15] 22.1 ok    
#>  single (20 µg/L) 1      18 20.3 (102%)    0.1   6.92 [6.75, 7.1]  23   ok
```

Each treatment follows its own schedule: its periods, fits, windows
(which start at its first application) and the dashed lines of the plot.
The weekly pulses build up to almost twice the nominal concentration.
Here the samples of the application days were taken after the
applications, and none right before them, so the trapezoidal rule cannot
interpolate up to each application and the time-weighted averages come
from the fitted curves:

``` r

calc_twa(p, windows = c(7, 28), method = "model", fit = dis_p)[
  c("treatment", "window", "twa", "twa_pct_nominal", "status")]
#>   treatment window       twa twa_pct_nominal status
#> 1    weekly      7  3.542055        70.84109     ok
#> 2    weekly     28  5.533129       110.66258     ok
#> 3    single      7 14.597363        72.98682     ok
#> 4    single     28  6.803065        34.01532     ok
```

``` r

plot_exposure(p, fit = dis_p, xlab = "Day")
```

![](cosmet_files/figure-html/unnamed-chunk-27-1.png)

## References

Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
fungicide azoxystrobin in two habitats representative of Mediterranean
coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267,
106828. <https://doi.org/10.1016/j.aquatox.2023.106828>

Brock TCM, Hammers-Wirtz M, Hommen U, Preuss TG, Ratte H-T, Roessink I,
Strauss T, Van den Brink PJ (2015). The minimum detectable difference
(MDD) and the interpretation of treatment-related effects of pesticides
in experimental ecosystems. *Environmental Science and Pollution
Research* 22, 1160–1174. <https://doi.org/10.1007/s11356-014-3398-2>

FOCUS (2014). *Generic guidance for estimating persistence and
degradation kinetics from environmental fate studies on pesticides in EU
registration*, version 1.1 (18 December 2014). Update of the report of
the FOCUS Work Group on Degradation Kinetics, EC document reference
Sanco/10058/2005 version 2.0 (2006).

Mair MM, Kattwinkel M, Jakoby O, Hartig F (2020). The minimum detectable
difference (MDD) concept for establishing trust in nonsignificant
results: a critical review. *Environmental Toxicology and Chemistry* 39,
2109–2123. <https://doi.org/10.1002/etc.4847>

van den Brink PJ, ter Braak CJF (1999). Principal response curves:
analysis of time-dependent multivariate responses of biological
community to stress. *Environmental Toxicology and Chemistry* 18,
138–148. <https://doi.org/10.1002/etc.5620180207>

Williams DA (1971). A test for differences between treatment means when
several dose levels are compared with a zero dose control. *Biometrics*
27, 103–117. <https://doi.org/10.2307/2528930>

Williams DA (1972). The comparison of several dose levels with a zero
dose control. *Biometrics* 28, 519–531.
<https://doi.org/10.2307/2556164>
