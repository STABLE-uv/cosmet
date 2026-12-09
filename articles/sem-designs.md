# Structural equation models of other designs: several stressors, delays and periods

[`vignette("sem")`](https://stable-uv.github.io/cosmet/articles/sem.md)
builds the structural equation model (SEM) of a series of concentrations
of one fungicide. The same functions fit the models of other designs:
several stressors in a factorial design (for example an insecticide and
three temperature regimes, as Hermann et al. 2024), groups made with any
rule, effects that take time to reach the next group, and periods of the
experiment compared with each other. This vignette shows them with
`multistress`, a simulated experiment whose true effects are known, so
that the estimates can be compared with the truth.

``` r

library(cosmet)
```

## Data

`multistress` has the counts of the phytoplankton, the zooplankton and
the macroinvertebrates of 24 mesocosms: an insecticide (0 or 1 µg/L) and
three temperature regimes (ambient, elevated and heatwaves) in six
treatments, sampled on days -7 to 56. The stressors act from day 0 to
day 28; then the mesocosms recover. `multistress_functions` has the
leaf-litter decomposition of each sample.

``` r

stressors <- unique(multistress[c("treatment", "insecticide", "temperature")])
stressors <- stressors[order(stressors$temperature, stressors$insecticide), ]
stressors
#>    treatment insecticide temperature
#> 8          C           0     ambient
#> 1          I           1     ambient
#> 85         E           0    elevated
#> 29        EI           1    elevated
#> 15         H           0    heatwave
#> 22        HI           1    heatwave
```

The treatments are labels, not a series of concentrations, so
[`meso_data()`](https://stable-uv.github.io/cosmet/reference/meso_data.md)
needs no `concentration_col`:

``` r

communities <- c("phytoplankton", "zooplankton", "macroinvertebrates")
counts <- lapply(stats::setNames(communities, communities), function(cm) {
  d <- subset(multistress, community == cm)
  meso_data(d, control = "C", zero_fill = FALSE, unit = unique(d$unit))
})
decomposition <- meso_data(multistress_functions, taxon_col = "endpoint", control = "C",
                           zero_fill = FALSE, unit = "g/day")
```

## Groups

[`assign_groups()`](https://stable-uv.github.io/cosmet/reference/assign_groups.md)
takes one rule per community: the whole community as one group, size
classes, the main type of the diet (for diet profiles such as those of
‘bwebs’) or a column of traits. Here the phytoplankton is one group, the
zooplankton is split by the mass of its taxa and the macroinvertebrates
go to their functional feeding group, a column of `multistress_traits`:

``` r

rules <- list(
  phytoplankton = rule_community("phytoplankton"),
  zooplankton = rule_size(breaks = 0.005, labels = c("microzooplankton", "macrozooplankton")),
  macroinvertebrates = rule_trait("ffg"))
groups <- assign_groups(multistress_traits, rules)
table(groups$group, groups$basis)
#>                   
#>                    community size trait
#>   collectors               0    0     1
#>   grazers                  0    0     3
#>   macrozooplankton         0    5     0
#>   microzooplankton         0    4     0
#>   phytoplankton            5    0     0
#>   predators                0    0     3
#>   shredders                0    0     3
totals <- group_totals(counts, groups, measure = "abundance")
```

A table of taxa and groups made by hand works the same way:
[`group_totals()`](https://stable-uv.github.io/cosmet/reference/group_totals.md)
needs only the columns `community`, `taxon` and `group`.

## Stressors and their interactions

The stressors come as a table with one row per treatment (`stressors`
above). A numeric column stays as it is; a text column or a factor
becomes one indicator per level but the first, the reference: here
`temperature_elevated` and `temperature_heatwave`, against the ambient
temperature. With two stressors,
[`sem_data()`](https://stable-uv.github.io/cosmet/reference/sem_data.md)
asks whether their interactions enter the model: `TRUE` adds the product
of the insecticide with each indicator.

``` r

sd21 <- sem_data(list(totals, decomposition), exposure = stressors, interactions = TRUE,
                 times = 21, A = c(phytoplankton = 1, microzooplankton = 1,
                                   macrozooplankton = 1, grazers = 1, shredders = 1,
                                   collectors = 1, predators = 1, decomposition = NA))
sd21
#> <meso_sem_data>
#> 24 samples (24 mesocosms; times 21)
#> Exposure: insecticide, temperature_elevated, temperature_heatwave
#> Interactions: insecticide_x_temperature_elevated, insecticide_x_temperature_heatwave
#> Responses (8): predators, collectors, grazers, shredders, phytoplankton, microzooplankton, macrozooplankton, decomposition
#> Transformation: by variable (see $variables)
```

The counts are transformed with $`\ln(x + 1)`$ and the decomposition is
left as it is. On the log scale, effects that add up multiply on the
scale of the counts: a product of stressors measures the departure from
multiplicative effects (Schäfer and Piggott 2018).

## A model of one sampling day

Day 21 is in the middle of the heatwaves. As Hermann et al. (2024), the
model writes a hypothesis: the insecticide affects the arthropods (the
macrozooplankton and the shredders), the temperature affects the
plankton and the decomposition, the two stressors interact on the
arthropods, the macrozooplankton grazes the phytoplankton and competes
with the microzooplankton, and the shredders break down the litter.
`direct` gives the direct effects of the stressors (the name of a
categorical stressor stands for its indicators); the food-web paths come
from `links`, here from the top down:

``` r

responses <- c("phytoplankton", "microzooplankton", "macrozooplankton", "shredders",
               "decomposition")
direct <- rbind(
  data.frame(from = "insecticide", to = c("macrozooplankton", "shredders")),
  data.frame(from = "temperature",
             to = c("phytoplankton", "microzooplankton", "macrozooplankton",
                    "decomposition")),
  expand.grid(from = c("insecticide_x_temperature_elevated",
                       "insecticide_x_temperature_heatwave"),
              to = c("macrozooplankton", "shredders"), stringsAsFactors = FALSE))
links <- data.frame(resource = "phytoplankton", consumer = "macrozooplankton")
others <- data.frame(from = c("macrozooplankton", "shredders"),
                     to = c("microzooplankton", "decomposition"))
top_down <- sem_model(sd21, structure = "foodweb", links = links, direction = "top_down",
                      direct = direct, paths = others, responses = responses)
fit_td <- fit_sem(top_down, engine = "lavaan")
fit_td
#> <meso_sem> lavaan, 24 rows (24 mesocosms), repeated samples: ignore
#> Chi-squared = 37.101, df = 18, p = 0.005; CFI = 0.896, RMSEA = 0.210, SRMR = 0.048, GFI = 0.974, AGFI = 0.921
#> Regressions (17), standardized; * p < 0.05:
#>   insecticide -> macrozooplankton: -0.85 *
#>   insecticide -> shredders: -0.91 *
#>   temperature_elevated -> phytoplankton: 0.25 *
#>   temperature_heatwave -> phytoplankton: 0.31 *
#>   temperature_elevated -> microzooplankton: 0.30 *
#>   temperature_heatwave -> microzooplankton: 0.40 *
#>   temperature_elevated -> macrozooplankton: -0.12
#>   temperature_heatwave -> macrozooplankton: -0.23 *
#>   temperature_elevated -> decomposition: 0.13
#>   temperature_heatwave -> decomposition: 0.17
#>   insecticide_x_temperature_elevated -> macrozooplankton: 0.02
#>   insecticide_x_temperature_heatwave -> macrozooplankton: -0.13
#>   insecticide_x_temperature_elevated -> shredders: 0.15
#>   insecticide_x_temperature_heatwave -> shredders: 0.02
#>   macrozooplankton -> phytoplankton: -0.81 *
#>   macrozooplankton -> microzooplankton: -0.64 *
#>   shredders -> decomposition: 0.83 *
```

Hermann et al. (2024) tested the direction of their paths against the
reversed one.
[`compare_sem()`](https://stable-uv.github.io/cosmet/reference/compare_sem.md)
sets models of the same variables and samples side by side; here, with
the phytoplankton feeding the macrozooplankton instead:

``` r

bottom_up <- sem_model(sd21, structure = "foodweb", links = links, direction = "bottom_up",
                       direct = direct, paths = others, responses = responses)
fit_bu <- fit_sem(bottom_up, engine = "lavaan")
compare_sem(top_down = fit_td, bottom_up = fit_bu)[
  , c("model", "chisq", "df", "p_value", "cfi", "aic", "delta_aic", "weight")]
#>       model    chisq df      p_value       cfi      aic delta_aic       weight
#> 1  top_down 37.10096 18 5.084091e-03 0.8964871 197.0118   0.00000 1.000000e+00
#> 2 bottom_up 70.95594 18 3.111940e-08 0.7130183 230.8668  33.85498 4.451271e-08
```

The bottom-up model cannot explain why the insecticide, which does not
touch the algae, raises the phytoplankton: the top-down model can,
through the grazers it removes. Neither fits well, because in the
simulation the grazing acts on the phytoplankton of the next sample (see
*Effects with a delay*).

### Effects of each combination of stressors

[`sem_scenarios()`](https://stable-uv.github.io/cosmet/reference/sem_scenarios.md)
gives the effect of changing the stressors from the control to the
values of each scenario, split into direct and indirect effects and,
when the combination includes a product, into the part of each stressor
(`main`) and that of their interaction:

``` r

scenarios <- data.frame(scenario = c("insecticide", "heatwave", "both"),
                        insecticide = c(1, 0, 1),
                        temperature = c("ambient", "heatwave", "heatwave"))
sc <- sem_scenarios(fit_td, scenarios, to = c("macrozooplankton", "phytoplankton"))
sc[, c("scenario", "to", "effect", "estimate", "lower", "upper")]
#>       scenario               to      effect   estimate        lower
#> 1  insecticide macrozooplankton      direct -2.4525375 -3.156014462
#> 2  insecticide macrozooplankton       total -2.4525375 -3.156014462
#> 3  insecticide    phytoplankton    indirect  1.6791841  1.124587285
#> 4  insecticide    phytoplankton       total  1.6791841  1.124587285
#> 5     heatwave macrozooplankton      direct -0.7096203 -1.406090559
#> 6     heatwave macrozooplankton       total -0.7096203 -1.406090559
#> 7     heatwave    phytoplankton      direct  0.8036928  0.319922920
#> 8     heatwave    phytoplankton    indirect  0.4858573 -0.001782743
#> 9     heatwave    phytoplankton       total  1.2895501  0.609301716
#> 10        both macrozooplankton      direct -3.6494104 -4.342461614
#> 11        both macrozooplankton       total -3.6494104 -4.342461614
#> 12        both macrozooplankton        main -3.1621578 -4.385846127
#> 13        both macrozooplankton interaction -0.4872526 -1.483300401
#> 14        both    phytoplankton      direct  0.8036928  0.319922920
#> 15        both    phytoplankton    indirect  2.4986497  1.833182127
#> 16        both    phytoplankton       total  3.3023425  2.552041631
#> 17        both    phytoplankton        main  2.9687342  1.982173852
#> 18        both    phytoplankton interaction  0.3336083 -0.339909787
#>           upper
#> 1  -1.753406996
#> 2  -1.753406996
#> 3   2.293946673
#> 4   2.293946673
#> 5   0.002561735
#> 6   0.002561735
#> 7   1.294759452
#> 8   0.989408654
#> 9   1.960324953
#> 10 -2.954416393
#> 11 -2.954416393
#> 12 -1.955313110
#> 13  0.511542148
#> 14  1.294759452
#> 15  3.236451031
#> 16  4.099687568
#> 17  4.018694502
#> 18  1.028284863
```

In the simulation, each sample the insecticide lowers the
macrozooplankton by 1.2 on the log scale, the heatwaves by 0.6 and both
together by 0.6 more, and half of each deficit persists to the next
sample: by day 21 the expected differences are about -2.1, -1.05 and
-1.05. The effect of the insecticide under heatwaves is the scenario
with both against the heatwave alone (a conditional effect; Preacher et
al. 2007):

``` r

sem_scenarios(fit_td, scenarios[3, ], reference = scenarios[2, -1],
              to = "macrozooplankton")[, c("effect", "estimate", "lower", "upper")]
#>        effect   estimate     lower      upper
#> 1      direct -2.9397901 -3.635594 -2.2519096
#> 2       total -2.9397901 -3.635594 -2.2519096
#> 3        main -2.4525375 -3.156014 -1.7534070
#> 4 interaction -0.4872526 -1.483300  0.5115421
```

With 24 mesocosms, the interaction is estimated with a wide interval.

## Effects with a delay

A grazer eats the algae that would have grown by the next sample. `lags`
in
[`sem_data()`](https://stable-uv.github.io/cosmet/reference/sem_data.md)
adds the value of a variable in the previous sample of the same mesocosm
(`macrozooplankton_lag1`), and `lag = 1` in
[`sem_model()`](https://stable-uv.github.io/cosmet/reference/sem_model.md)
sends the food-web paths from the earlier sample of the cause to the
current one of the effect. With `autoregressive = TRUE` each group also
depends on its own earlier value; without it, the delayed paths carry
the persistence of the groups too. Four samples per mesocosm (days 7 to
28) need `repeated`: with piecewiseSEM, a random intercept for each
mesocosm.

``` r

sd_lag <- sem_data(totals, exposure = stressors, interactions = TRUE,
                   lags = list(macrozooplankton = 1, phytoplankton = 1),
                   times = c(7, 14, 21, 28), A = 1)
zoo <- c("phytoplankton", "microzooplankton", "macrozooplankton")
grazing <- sem_model(sd_lag, structure = "foodweb",
                     links = data.frame(resource = "phytoplankton",
                                        consumer = "macrozooplankton"),
                     direction = "top_down", lag = 1, autoregressive = TRUE,
                     paths = others[1, ], responses = zoo)
fit_lag <- fit_sem(grazing, engine = "piecewiseSEM", repeated = "random")
fit_lag
#> <meso_sem> piecewiseSEM, 96 rows (24 mesocosms), repeated samples: random
#> Fisher's C = 11.867, df = 10, p = 0.294; chi-squared = 6.983, df = 5, p = 0.222; AIC = 803.552
#> Regressions (29), standardized; * p < 0.05:
#>   insecticide -> phytoplankton: 0.11
#>   temperature_elevated -> phytoplankton: 0.10 *
#>   temperature_heatwave -> phytoplankton: 0.18 *
#>   insecticide_x_temperature_elevated -> phytoplankton: 0.02
#>   insecticide_x_temperature_heatwave -> phytoplankton: 0.00
#>   insecticide -> microzooplankton: 0.26
#>   temperature_elevated -> microzooplankton: 0.52 *
#>   temperature_heatwave -> microzooplankton: 0.52 *
#>   insecticide_x_temperature_elevated -> microzooplankton: -0.12
#>   insecticide_x_temperature_heatwave -> microzooplankton: 0.07
#>   insecticide -> macrozooplankton: -0.52 *
#>   temperature_elevated -> macrozooplankton: -0.07
#>   temperature_heatwave -> macrozooplankton: -0.13 *
#>   insecticide_x_temperature_elevated -> macrozooplankton: -0.01
#>   insecticide_x_temperature_heatwave -> macrozooplankton: -0.14 *
#>   insecticide -> macrozooplankton_lag1: -0.49 *
#>   temperature_elevated -> macrozooplankton_lag1: -0.08
#>   temperature_heatwave -> macrozooplankton_lag1: -0.04
#>   insecticide_x_temperature_elevated -> macrozooplankton_lag1: 0.02
#>   insecticide_x_temperature_heatwave -> macrozooplankton_lag1: -0.31 *
#>   insecticide -> phytoplankton_lag1: 0.37 *
#>   temperature_elevated -> phytoplankton_lag1: 0.21
#>   temperature_heatwave -> phytoplankton_lag1: 0.18
#>   insecticide_x_temperature_elevated -> phytoplankton_lag1: 0.01
#>   insecticide_x_temperature_heatwave -> phytoplankton_lag1: 0.21
#>   macrozooplankton_lag1 -> phytoplankton: -0.44 *
#>   phytoplankton_lag1 -> phytoplankton: 0.44 *
#>   macrozooplankton_lag1 -> macrozooplankton: 0.41 *
#>   macrozooplankton -> microzooplankton: -0.38 *
#> Residual covariances: 1 (1 significant: macrozooplankton_lag1 ~~ phytoplankton_lag1 -0.67)
```

The coefficient of `macrozooplankton_lag1` on the phytoplankton is the
grazing (true value -0.5 on the log scale):

``` r

co <- fit_lag$coefficients
co[co$from == "macrozooplankton_lag1", c("from", "to", "estimate", "std_error", "p_value")]
#>                     from                 to   estimate  std_error p_value
#> 26 macrozooplankton_lag1      phytoplankton -0.3963546 0.04717062       0
#> 28 macrozooplankton_lag1   macrozooplankton  0.4280979 0.04789454       0
#> 30 macrozooplankton_lag1 phytoplankton_lag1 -0.6748000         NA       0
```

``` r

plot_sem(fit_lag)
```

![Path diagram with the stressors at the bottom, the macrozooplankton
and phytoplankton of the previous sample in the middle and the current
phytoplankton, microzooplankton and macrozooplankton on top: the earlier
macrozooplankton lowers the phytoplankton, and the insecticide lowers
the
macrozooplankton](sem-designs_files/figure-html/unnamed-chunk-13-1.png)

The insecticide now raises the phytoplankton through the
macrozooplankton of the earlier sample:

``` r

sem_scenarios(fit_lag, scenarios[1, ], to = "phytoplankton")[
  , c("effect", "estimate", "lower", "upper")]
#>     effect  estimate      lower     upper
#> 1   direct 0.2697299 0.02337306 0.5105086
#> 2 indirect 0.9077119 0.50883192 1.3223968
#> 3    total 1.1774419 0.72388260 1.6329539
```

## Periods of the experiment

The same model can be fitted to each period, with `by` in
[`sem_data()`](https://stable-uv.github.io/cosmet/reference/sem_data.md)
(here a table by sampling day) and `group` in
[`fit_sem()`](https://stable-uv.github.io/cosmet/reference/fit_sem.md).
`differences` tests whether each regression differs between the groups:

``` r

period <- data.frame(time = c(-7, 7, 14, 21, 28, 42, 56),
                     period = c("before", "exposure", "exposure", "exposure", "exposure",
                                "recovery", "recovery"))
sd_per <- sem_data(totals, exposure = stressors, interactions = FALSE, by = period,
                   times = c(7, 14, 21, 28, 42, 56), A = 1)
inverts <- sem_model(sd_per, structure = "foodweb",
                     links = data.frame(resource = c("grazers", "collectors"),
                                        consumer = "predators"),
                     direction = "bottom_up",
                     responses = c("grazers", "shredders", "collectors", "predators"))
fit_per <- fit_sem(inverts, engine = "lavaan", repeated = "ignore", group = "period")
fit_per
#> <meso_sem_multigroup> lavaan, groups by period: exposure (96 rows), recovery (48 rows); repeated samples: ignore
#>   exposure: Chi-squared = 8.286, df = 4, p = 0.082; CFI = 0.967, RMSEA = 0.106, SRMR = 0.042, GFI = 0.979, AGFI = 0.850
#>   recovery: Chi-squared = 3.706, df = 4, p = 0.447; CFI = 1.000, RMSEA = 0.000, SRMR = 0.042, GFI = 0.968, AGFI = 0.775
#> Equal regressions in all groups: chi-squared = 48.217, df = 14, p = 0.000
#> Regressions that differ between groups (p < 0.05): insecticide -> grazers (p = 0.010); insecticide -> shredders (p = 0.000); insecticide -> collectors (p = 0.028)
d <- fit_per$differences
d[d$from == "insecticide", ]
#>           from         to statistic df      p_value significant
#> 1  insecticide    grazers  6.650672  1 9.911841e-03        TRUE
#> 4  insecticide  shredders 31.810905  1 1.699360e-08        TRUE
#> 7  insecticide collectors  4.799576  1 2.846674e-02        TRUE
#> 10 insecticide  predators  2.615003  1 1.058573e-01       FALSE
```

The effect of the insecticide on the shredders, strong during the
exposure, fades in the recovery.
[`sem_effects()`](https://stable-uv.github.io/cosmet/reference/sem_effects.md)
and
[`sem_scenarios()`](https://stable-uv.github.io/cosmet/reference/sem_scenarios.md)
take the multigroup fit and give the effects in each period;
[`plot_sem()`](https://stable-uv.github.io/cosmet/reference/plot_sem.md)
draws one group (`fit_per$fits$recovery`). With `repeated = "ignore"`,
the samples of the same mesocosm count as independent: the tests are too
optimistic, and `repeated = "random"` with piecewiseSEM is the
alternative.

## Choices

- **The stressors.** Indicators for the levels of a categorical stressor
  keep the regimes apart (elevated temperature and heatwaves can act
  differently); a numeric column (the mean warming, a measured
  concentration) assumes a straight-line effect.
- **Interactions.** `interactions` has no default with two or more
  stressors. On the scale of $`\ln(x + 1)`$ a product measures the
  departure from multiplicative effects; on the raw scale, from additive
  ones.
- **Delays and persistence.** A delayed path needs the lag of its cause;
  with `autoregressive = FALSE` the delayed paths also carry the
  persistence of the groups.
- **Comparing models.** AIC compares models of the same variables and
  samples; a difference below about 2 does not favour either (Burnham
  and Anderson 2002).

## References

Burnham KP, Anderson DR (2002). *Model Selection and Multimodel
Inference: A Practical Information-Theoretic Approach*, 2nd edition.
Springer, New York. <https://doi.org/10.1007/b97636>

Hermann M, Polazzo F, Cherta L, Crettaz-Minaglia M, García-Astillero A,
Peeters ETHM, Rico A, Van den Brink PJ (2024). Combined stress of an
insecticide and heatwaves or elevated temperature induce community and
food web effects in a Mediterranean freshwater ecosystem. *Water
Research* 260, 121903. <https://doi.org/10.1016/j.watres.2024.121903>

Preacher KJ, Rucker DD, Hayes AF (2007). Addressing moderated mediation
hypotheses: theory, methods, and prescriptions. *Multivariate Behavioral
Research* 42, 185–227. <https://doi.org/10.1080/00273170701341316>

Schäfer RB, Piggott JJ (2018). Advancing understanding and prediction in
multiple stressor research through a mechanistic basis for null models.
*Global Change Biology* 24, 1817–1826.
<https://doi.org/10.1111/gcb.14073>
