# Structural equation models with counts, densities and proportions

The structural equation models (SEM) of
[`vignette("sem")`](https://stable-uv.github.io/cosmet/articles/sem.md)
and
[`vignette("sem-designs")`](https://stable-uv.github.io/cosmet/articles/sem-designs.md)
are linear models of transformed abundances, $`\ln(A x + 1)`$. Counts,
densities and proportions have distributions of their own: the variance
of a count grows with its mean, a density is positive, a proportion lies
between 0 and 1. With `family`,
[`fit_sem()`](https://stable-uv.github.io/cosmet/reference/fit_sem.md)
fits each response with its own distribution, as a generalized linear
mixed model, and
[`sem_scenarios()`](https://stable-uv.github.io/cosmet/reference/sem_scenarios.md)
then simulates the direct and indirect effects of the stressors, which
are no longer products of coefficients. This vignette shows both with
the data of Hermann et al. (2024): an insecticide and three temperature
regimes in outdoor mesocosms.

``` r

library(cosmet)
```

## Data

Hermann et al. (2024) exposed 24 mesocosms in central Spain to
imidacloprid (0 or 1 µg/L, applied on days 0, 14 and 28) and to three
temperature regimes (ambient; elevated, 4 °C above ambient; and three
heatwaves of 7 days, 8 °C above the mean ambient temperature), with four
replicates of each combination. The temperature treatments lasted until
day 42 (the treatment phase); then the mesocosms recovered until day 84.
`hermann2024` has the phytoplankton, zooplankton and macroinvertebrates,
`hermann2024_functions` the leaf litter lost in fine-mesh bags
(microbial decomposition) and in coarse-mesh bags (macroinvertebrate
feeding), and `hermann2024_traits` the taxonomic group of each taxon.

``` r

stressors <- unique(hermann2024[c("treatment", "imidacloprid", "temperature")])
stressors[order(stressors$temperature, stressors$imidacloprid), ]
#>    treatment imidacloprid temperature
#> 92       C0A            0     ambient
#> 15       C1A            1     ambient
#> 50       C0E            0    elevated
#> 1        C1E            1    elevated
#> 8       C0HW            0   heatwaves
#> 57      C1HW            1   heatwaves
```

The source codes the mesocosms of the communities and those of the
litter bags differently; `hermann2024` gives both the same numbers (see
the section *Mesocosms* of
[`?hermann2024`](https://stable-uv.github.io/cosmet/reference/hermann2024.md)),
so that a sample of the communities and the litter of the same mesocosm
and week can enter the same model.

The macroinvertebrates were sampled three days before the plankton, and
the litter bags were collected one day after it. Each is paired with the
plankton sampling of the same week, and the model uses the three
samplings of the treatment phase (days 10, 24 and 38):

``` r

days <- c(10, 24, 38)
com <- hermann2024
macro <- com$community == "macroinvertebrates"
com$time[macro] <- com$time[macro] + 3
com <- com[com$time %in% days, ]
litter <- hermann2024_functions
litter$time <- litter$time - 1
litter <- litter[litter$time %in% days, ]
communities <- c("phytoplankton", "zooplankton", "macroinvertebrates")
counts <- lapply(stats::setNames(communities, communities), function(cm) {
  meso_data(com[com$community == cm, ], control = "C0A", zero_fill = FALSE)
})
decomposition <- meso_data(litter, taxon_col = "endpoint", control = "C0A",
                           zero_fill = FALSE, unit = "proportion of initial mass")
```

## Groups

Imidacloprid is a neonicotinoid insecticide, so the macroinvertebrates
are split into insects and the rest (molluscs, crustaceans, annelids,
flatworms and mites); the zooplankton into its taxonomic groups; and the
ciliates counted with the phytoplankton are left out of it.

``` r

traits <- hermann2024_traits
traits$group <- traits$taxon_group
traits$group[traits$community == "macroinvertebrates" & traits$group != "insects"] <-
  "other_macroinvertebrates"
rules <- list(phytoplankton = rule_trait("group"), zooplankton = rule_trait("group"),
              macroinvertebrates = rule_trait("group"))
groups <- assign_groups(traits, rules)
totals <- group_totals(counts, groups, measure = "abundance")
aggregate(value ~ group, data = totals,
          FUN = function(v) c(min = min(v), median = stats::median(v), zeros = sum(v == 0)))
#>                      group    value.min value.median  value.zeros
#> 1                 ciliates 0.000000e+00 5.580250e+06 2.000000e+00
#> 2              cladocerans 3.200000e+00 3.080000e+01 0.000000e+00
#> 3                 copepods 5.470000e+00 8.622085e+01 0.000000e+00
#> 4                  insects 2.500000e+01 6.250000e+01 0.000000e+00
#> 5                ostracods 0.000000e+00 4.000000e-01 2.000000e+01
#> 6 other_macroinvertebrates 2.000000e+00 4.300000e+01 0.000000e+00
#> 7            phytoplankton 1.274150e+07 2.102390e+08 0.000000e+00
#> 8                 rotifers 0.000000e+00 5.696705e+01 2.000000e+00
```

The insects and the other macroinvertebrates are counts of individuals;
the zooplankton (individuals per litre) and the phytoplankton are
densities, and the litter lost is a proportion. The rotifers are absent
from two samples and the ostracods from many: a model of positive
densities cannot hold them, and they stay out of the model.

## Stressors and sampling days

The stressors are imidacloprid (its nominal concentration, 0 or 1 µg/L)
and the temperature regime (a factor, whose levels become indicators
against the ambient temperature), with their products. The sampling day
is a covariate, categorical as well, so that each response can change
from one sampling to the next. The responses are not transformed (`A` is
left out): the families below model them on their own scale.

``` r

sampling <- data.frame(time = days, day = factor(paste0("d", days)))
sd <- sem_data(list(totals, decomposition), exposure = stressors, covariates = sampling,
               interactions = TRUE)
sd
#> <meso_sem_data>
#> 72 samples (24 mesocosms; times 10, 24, 38)
#> Exposure: imidacloprid, temperature_elevated, temperature_heatwaves
#> Interactions: imidacloprid_x_temperature_elevated, imidacloprid_x_temperature_heatwaves
#> Covariates: day_d24, day_d38
#> Responses (10): insects, other_macroinvertebrates, phytoplankton, ciliates, cladocerans, copepods, ostracods, rotifers, macroinvertebrate_feeding, microbial_decomposition
#> Transformation: none
#> Rows with unknown values: 2
```

## The model

The hypothesis is that the stressors and the sampling day can act on
every response; that the insects, which include predators such as
*Chaoborus*, backswimmers and dragonflies, eat copepods and cladocerans;
that the zooplankton grazes the phytoplankton; and that the leaf litter
lost in the coarse-mesh bags depends on the insects, on the other
macroinvertebrates (which include the amphipod *Echinogammarus*) and on
the microbial decomposition, which also acts in those bags.

``` r

links <- data.frame(resource = c("copepods", "cladocerans", "phytoplankton", "phytoplankton"),
                    consumer = c("insects", "insects", "copepods", "cladocerans"))
feeding <- data.frame(from = c("insects", "other_macroinvertebrates",
                               "microbial_decomposition"),
                      to = "macroinvertebrate_feeding")
responses <- c("insects", "other_macroinvertebrates", "copepods", "cladocerans",
               "phytoplankton", "microbial_decomposition", "macroinvertebrate_feeding")
model <- sem_model(sd, structure = "foodweb", links = links, direction = "top_down",
                   paths = feeding, responses = responses)
```

## Families

Each response gets the family of its kind of data:

- **Counts** of insects and of the other macroinvertebrates:
  `"negative_binomial"`, a count whose variance exceeds its mean (log
  link). Within a treatment and a day, the variance of the insect counts
  is many times their mean, more than a Poisson count allows:

``` r

ins <- sd$data[c("treatment", "time", "insects")]
spread <- aggregate(insects ~ treatment + time, data = ins,
                    FUN = function(v) stats::var(v) / mean(v))
summary(spread$insects)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.2529  2.7207  3.7199  5.2760  6.7548 14.9619
```

- **Densities** of copepods, cladocerans and phytoplankton: `"gamma"`,
  positive values whose standard deviation grows with the mean (log
  link).
- **Proportions** of litter lost: `"beta"`, values between 0 and 1
  (logit link).

``` r

families <- c(insects = "negative_binomial", other_macroinvertebrates = "negative_binomial",
              copepods = "gamma", cladocerans = "gamma", phytoplankton = "gamma",
              microbial_decomposition = "beta", macroinvertebrate_feeding = "beta")
```

## Fit

Each mesocosm was sampled three times, so every model has a random
intercept for the mesocosm (`repeated = "random"`). The generalized
models are fitted with glmmTMB (Brooks et al. 2017), the Gaussian ones
(none here) with nlme.

``` r

fit <- fit_sem(model, engine = "piecewiseSEM", repeated = "random", family = families)
fit
#> <meso_sem> piecewiseSEM, 70 rows (24 mesocosms), repeated samples: random
#> Families (others Gaussian): insects: negative_binomial (log link); other_macroinvertebrates: negative_binomial (log link); copepods: gamma (log link); cladocerans: gamma (log link); phytoplankton: gamma (log link); microbial_decomposition: beta (logit link); macroinvertebrate_feeding: beta (logit link)
#> Fisher's C = 24.969, df = 28, p = 0.630; AIC = 5324.188
#> Regressions (56), standardized; * p < 0.05:
#>   imidacloprid -> insects: -0.08
#>   temperature_elevated -> insects: -0.49 *
#>   temperature_heatwaves -> insects: -0.24
#>   imidacloprid_x_temperature_elevated -> insects: -0.02
#>   imidacloprid_x_temperature_heatwaves -> insects: -0.15
#>   day_d24 -> insects: -0.63 *
#>   day_d38 -> insects: -0.40 *
#>   imidacloprid -> other_macroinvertebrates: 0.43
#>   temperature_elevated -> other_macroinvertebrates: 0.13
#>   temperature_heatwaves -> other_macroinvertebrates: 0.15
#>   imidacloprid_x_temperature_elevated -> other_macroinvertebrates: -0.18
#>   imidacloprid_x_temperature_heatwaves -> other_macroinvertebrates: -0.45
#>   day_d24 -> other_macroinvertebrates: -0.38 *
#>   day_d38 -> other_macroinvertebrates: -0.60 *
#>   imidacloprid -> copepods: -0.38
#>   temperature_elevated -> copepods: -0.18
#>   temperature_heatwaves -> copepods: -0.40
#>   imidacloprid_x_temperature_elevated -> copepods: 0.25
#>   imidacloprid_x_temperature_heatwaves -> copepods: 0.71 *
#>   day_d24 -> copepods: 0.51 *
#>   day_d38 -> copepods: 0.45 *
#>   imidacloprid -> cladocerans: 0.05
#>   temperature_elevated -> cladocerans: -0.01
#>   temperature_heatwaves -> cladocerans: 0.01
#>   imidacloprid_x_temperature_elevated -> cladocerans: 0.12
#>   imidacloprid_x_temperature_heatwaves -> cladocerans: -0.12
#>   day_d24 -> cladocerans: 0.43 *
#>   day_d38 -> cladocerans: 0.59 *
#>   imidacloprid -> phytoplankton: -0.12
#>   temperature_elevated -> phytoplankton: -0.30 *
#>   temperature_heatwaves -> phytoplankton: -0.59 *
#>   imidacloprid_x_temperature_elevated -> phytoplankton: 0.03
#>   imidacloprid_x_temperature_heatwaves -> phytoplankton: 0.25
#>   day_d24 -> phytoplankton: 0.15
#>   day_d38 -> phytoplankton: 0.20 *
#>   imidacloprid -> microbial_decomposition: -0.03
#>   temperature_elevated -> microbial_decomposition: 0.33 *
#>   temperature_heatwaves -> microbial_decomposition: 0.55 *
#>   imidacloprid_x_temperature_elevated -> microbial_decomposition: 0.03
#>   imidacloprid_x_temperature_heatwaves -> microbial_decomposition: -0.29
#>   day_d24 -> microbial_decomposition: -0.13
#>   day_d38 -> microbial_decomposition: 0.47 *
#>   imidacloprid -> macroinvertebrate_feeding: 0.11
#>   temperature_elevated -> macroinvertebrate_feeding: 0.38 *
#>   temperature_heatwaves -> macroinvertebrate_feeding: 0.72 *
#>   imidacloprid_x_temperature_elevated -> macroinvertebrate_feeding: -0.08
#>   imidacloprid_x_temperature_heatwaves -> macroinvertebrate_feeding: -0.31
#>   day_d24 -> macroinvertebrate_feeding: -0.08
#>   day_d38 -> macroinvertebrate_feeding: 0.12
#>   insects -> copepods: 0.00
#>   insects -> cladocerans: 0.01
#>   copepods -> phytoplankton: 0.02
#>   cladocerans -> phytoplankton: 0.16
#>   insects -> macroinvertebrate_feeding: 0.04
#>   other_macroinvertebrates -> macroinvertebrate_feeding: -0.30 *
#>   microbial_decomposition -> macroinvertebrate_feeding: 0.03
```

Fisher’s C combines the tests of the paths that the model leaves out
(the tests of directed separation). A large p-value means that the data
do not contradict the missing paths. With links that are not linear, a
missing path between two responses is tested in both directions and the
smaller p-value is kept, and the $`\chi^2`$ of Shipley and Douma (2020),
which depends on the same choice, is not given.

``` r

fit$dsep[order(fit$dsep$p_value)[1:5], ]
#>                                                      claim test df statistic
#> 8                 copepods ~ microbial_decomposition + ... coef 70 -1.891467
#> 1                 other_macroinvertebrates ~ insects + ... coef 70 -1.181623
#> 7           phytoplankton ~ other_macroinvertebrates + ... coef 70  1.152983
#> 4 other_macroinvertebrates ~ microbial_decomposition + ... coef 70  1.048093
#> 9              cladocerans ~ microbial_decomposition + ... coef 70 -0.874098
#>      p_value
#> 8 0.05856208
#> 1 0.23735548
#> 7 0.24891743
#> 4 0.29459560
#> 9 0.38206488
fit$r2
#>                    variable        r2 r2_conditional
#> 1                   insects 0.4022074      0.5252780
#> 2  other_macroinvertebrates 0.3355354      0.6301335
#> 3   microbial_decomposition 0.5393023             NA
#> 4                  copepods 0.3411345      0.5445526
#> 5               cladocerans 0.5585065             NA
#> 6 macroinvertebrate_feeding 0.5560381             NA
#> 7             phytoplankton 0.4884604      0.5389083
```

The coefficients of these responses are on the scale of their links: the
logarithm of the expected count or density, or the logit of the expected
proportion. With a log link, $`e^{\beta}`$ is the factor by which a
stressor multiplies the expected value, the other causes being equal:

``` r

co <- fit$coefficients
st <- co[co$type == "regression" & co$from %in% c("imidacloprid", "temperature_elevated",
                                                  "temperature_heatwaves"), ]
data.frame(st[c("from", "to")], factor = round(exp(st$estimate), 2),
           p_value = round(st$p_value, 3))
#>                     from                        to factor p_value
#> 1           imidacloprid                   insects   0.95   0.700
#> 2   temperature_elevated                   insects   0.73   0.023
#> 3  temperature_heatwaves                   insects   0.86   0.247
#> 8           imidacloprid  other_macroinvertebrates   1.84   0.089
#> 9   temperature_elevated  other_macroinvertebrates   1.22   0.587
#> 10 temperature_heatwaves  other_macroinvertebrates   1.26   0.524
#> 15          imidacloprid                  copepods   0.49   0.127
#> 16  temperature_elevated                  copepods   0.69   0.458
#> 17 temperature_heatwaves                  copepods   0.45   0.093
#> 22          imidacloprid               cladocerans   1.14   0.662
#> 23  temperature_elevated               cladocerans   0.97   0.920
#> 24 temperature_heatwaves               cladocerans   1.03   0.910
#> 29          imidacloprid             phytoplankton   0.72   0.396
#> 30  temperature_elevated             phytoplankton   0.41   0.023
#> 31 temperature_heatwaves             phytoplankton   0.18   0.000
#> 36          imidacloprid   microbial_decomposition   0.96   0.856
#> 37  temperature_elevated   microbial_decomposition   1.63   0.036
#> 38 temperature_heatwaves   microbial_decomposition   2.17   0.000
#> 43          imidacloprid macroinvertebrate_feeding   1.14   0.514
#> 44  temperature_elevated macroinvertebrate_feeding   1.68   0.015
#> 45 temperature_heatwaves macroinvertebrate_feeding   2.60   0.000
```

[`plot_sem()`](https://stable-uv.github.io/cosmet/reference/plot_sem.md)
draws the paths whose coefficients are significant, with the
standardized coefficients (for these families, on the scale of the link;
see
[`?fit_sem`](https://stable-uv.github.io/cosmet/reference/fit_sem.md)).
Shorter names keep the boxes apart:

``` r

short <- c(imidacloprid = "Imidacloprid", temperature_elevated = "Elevated",
           temperature_heatwaves = "Heatwaves",
           imidacloprid_x_temperature_elevated = "Imidacloprid\n× elevated",
           imidacloprid_x_temperature_heatwaves = "Imidacloprid\n× heatwaves",
           day_d24 = "Day 24", day_d38 = "Day 38", phytoplankton = "Phytoplankton",
           cladocerans = "Cladocerans", copepods = "Copepods", insects = "Insects",
           other_macroinvertebrates = "Other macro-\ninvertebrates",
           microbial_decomposition = "Microbial\ndecomposition",
           macroinvertebrate_feeding = "Macroinvertebrate\nfeeding")
plot_sem(fit, labels = short)
```

![Paths of the model with significant standardized coefficients: the
temperature regimes and the sampling days act on most groups and on the
decomposition of the leaf
litter.](sem-glmm_files/figure-html/unnamed-chunk-13-1.png)

## Effects of the stressors

The effect of the heatwaves on the phytoplankton through the copepods is
not the product of two coefficients: the expected density of the
copepods is $`e^{\eta}`$, not linear in the stressors, and the
phytoplankton responds to it on another scale.
[`sem_scenarios()`](https://stable-uv.github.io/cosmet/reference/sem_scenarios.md)
simulates instead: it computes every response of each sample of the
data, in the order of the paths, with the stressors of a scenario and
with those of the control, and compares the mean expected values (the
parametric g-formula; Robins 1986; Imai et al. 2010). With random
intercepts, `random` says whether the expected values average over
mesocosms (`"marginal"`) or belong to a mesocosm with an average
intercept (`"conditional"`). The sampling day keeps its observed values,
so the effects average over the three samplings.

``` r

scenarios <- data.frame(
  scenario = c("imidacloprid", "elevated", "heatwaves", "imidacloprid and heatwaves"),
  imidacloprid = c(1, 0, 0, 1),
  temperature = c("ambient", "elevated", "heatwaves", "heatwaves"))
eff <- sem_scenarios(fit, scenarios, random = "marginal", n_draws = 400)
tot <- eff[eff$effect == "total", ]
data.frame(tot[c("scenario", "to")], ratio = round(tot$ratio, 2),
           lower = round(tot$ratio_lower, 2), upper = round(tot$ratio_upper, 2))
#>                      scenario                        to ratio lower upper
#> 2                imidacloprid                   insects  0.95  0.74  1.25
#> 4                imidacloprid  other_macroinvertebrates  1.84  0.92  3.48
#> 7                imidacloprid                  copepods  0.49  0.19  1.17
#> 10               imidacloprid               cladocerans  1.14  0.60  1.98
#> 13               imidacloprid             phytoplankton  0.73  0.30  1.81
#> 15               imidacloprid   microbial_decomposition  0.96  0.63  1.44
#> 18               imidacloprid macroinvertebrate_feeding  1.00  0.67  1.46
#> 20                   elevated                   insects  0.73  0.55  0.93
#> 22                   elevated  other_macroinvertebrates  1.22  0.58  2.52
#> 25                   elevated                  copepods  0.69  0.29  1.88
#> 28                   elevated               cladocerans  0.95  0.48  1.70
#> 31                   elevated             phytoplankton  0.40  0.16  0.93
#> 33                   elevated   microbial_decomposition  1.51  1.01  2.15
#> 36                   elevated macroinvertebrate_feeding  1.51  1.02  2.15
#> 38                  heatwaves                   insects  0.86  0.67  1.11
#> 40                  heatwaves  other_macroinvertebrates  1.26  0.63  2.46
#> 43                  heatwaves                  copepods  0.45  0.17  1.13
#> 46                  heatwaves               cladocerans  1.03  0.56  1.97
#> 49                  heatwaves             phytoplankton  0.18  0.07  0.41
#> 51                  heatwaves   microbial_decomposition  1.91  1.27  2.87
#> 54                  heatwaves macroinvertebrate_feeding  2.18  1.52  3.11
#> 56 imidacloprid and heatwaves                   insects  0.73  0.56  0.94
#> 60 imidacloprid and heatwaves  other_macroinvertebrates  0.99  0.47  1.92
#> 65 imidacloprid and heatwaves                  copepods  1.32  0.59  3.50
#> 70 imidacloprid and heatwaves               cladocerans  0.77  0.45  1.36
#> 75 imidacloprid and heatwaves             phytoplankton  0.31  0.13  0.76
#> 79 imidacloprid and heatwaves   microbial_decomposition  1.21  0.84  1.81
#> 84 imidacloprid and heatwaves macroinvertebrate_feeding  1.61  1.16  2.28
```

A ratio is the expected value in the scenario divided by that in the
control: 0.5 halves the expected density, 2 doubles it. The columns
`estimate`, `lower` and `upper` give the same effects as differences, in
the units of each response.

In this model, the heatwaves multiply the expected density of the
phytoplankton by 0.18 (95 % interval 0.07 to 0.41) and the leaf litter
lost in the coarse-mesh bags by 2.18 (95 % interval 1.52 to 3.11); the
elevated temperature multiplies the insects by 0.73 (95 % interval 0.55
to 0.93). Imidacloprid alone, at 1 µg/L, has no clear effect on any of
the responses (every interval includes 1).

The direct effect changes the stressors of a response but keeps its
causes as they are in the control; the indirect effect is the rest, the
part that comes through other responses. As ratios they multiply to the
total. Here the paths between groups are weak, so the indirect effects
are close to 1 and the effects of the stressors on the phytoplankton and
on the litter are mostly direct:

``` r

pf <- eff[eff$to %in% c("phytoplankton", "macroinvertebrate_feeding") &
            eff$effect %in% c("direct", "indirect", "total"), ]
data.frame(pf[c("scenario", "to", "effect")], ratio = round(pf$ratio, 2),
           lower = round(pf$ratio_lower, 2), upper = round(pf$ratio_upper, 2))
#>                      scenario                        to   effect ratio lower
#> 11               imidacloprid             phytoplankton   direct  0.72  0.34
#> 12               imidacloprid             phytoplankton indirect  1.02  0.59
#> 13               imidacloprid             phytoplankton    total  0.73  0.30
#> 16               imidacloprid macroinvertebrate_feeding   direct  1.13  0.79
#> 17               imidacloprid macroinvertebrate_feeding indirect  0.89  0.74
#> 18               imidacloprid macroinvertebrate_feeding    total  1.00  0.67
#> 29                   elevated             phytoplankton   direct  0.41  0.18
#> 30                   elevated             phytoplankton indirect  0.97  0.65
#> 31                   elevated             phytoplankton    total  0.40  0.16
#> 34                   elevated macroinvertebrate_feeding   direct  1.57  1.10
#> 35                   elevated macroinvertebrate_feeding indirect  0.96  0.79
#> 36                   elevated macroinvertebrate_feeding    total  1.51  1.02
#> 47                  heatwaves             phytoplankton   direct  0.18  0.09
#> 48                  heatwaves             phytoplankton indirect  0.98  0.58
#> 49                  heatwaves             phytoplankton    total  0.18  0.07
#> 52                  heatwaves macroinvertebrate_feeding   direct  2.23  1.62
#> 53                  heatwaves macroinvertebrate_feeding indirect  0.98  0.80
#> 54                  heatwaves macroinvertebrate_feeding    total  2.18  1.52
#> 73 imidacloprid and heatwaves             phytoplankton   direct  0.32  0.14
#> 74 imidacloprid and heatwaves             phytoplankton indirect  0.95  0.63
#> 75 imidacloprid and heatwaves             phytoplankton    total  0.31  0.13
#> 82 imidacloprid and heatwaves macroinvertebrate_feeding   direct  1.64  1.14
#> 83 imidacloprid and heatwaves macroinvertebrate_feeding indirect  0.98  0.82
#> 84 imidacloprid and heatwaves macroinvertebrate_feeding    total  1.61  1.16
#>    upper
#> 11  1.59
#> 12  1.54
#> 13  1.81
#> 16  1.61
#> 17  1.03
#> 18  1.46
#> 29  0.90
#> 30  1.36
#> 31  0.93
#> 34  2.33
#> 35  1.16
#> 36  2.15
#> 47  0.39
#> 48  1.41
#> 49  0.41
#> 52  3.22
#> 53  1.20
#> 54  3.11
#> 73  0.70
#> 74  1.52
#> 75  0.76
#> 82  2.40
#> 83  1.17
#> 84  2.28
```

With both stressors, the part `"interaction"` compares the scenario with
the same scenario whose product of imidacloprid and heatwaves keeps its
value in the control (0): a ratio of 1 means that the two stressors
combine as their separate effects multiply, as expected under the
multiplicative null model on the log scale (Schäfer and Piggott 2018).

``` r

both <- eff[eff$scenario == "imidacloprid and heatwaves" &
              eff$effect %in% c("main", "interaction"), ]
data.frame(both[c("to", "effect")], ratio = round(both$ratio, 2),
           lower = round(both$ratio_lower, 2), upper = round(both$ratio_upper, 2))
#>                           to      effect ratio lower upper
#> 57                   insects        main  0.82  0.54  1.30
#> 58                   insects interaction  0.89  0.59  1.25
#> 61  other_macroinvertebrates        main  2.31  0.68  7.38
#> 62  other_macroinvertebrates interaction  0.43  0.15  1.09
#> 66                  copepods        main  0.22  0.04  1.03
#> 67                  copepods interaction  5.95  1.74 22.48
#> 71               cladocerans        main  1.17  0.40  3.44
#> 72               cladocerans interaction  0.66  0.28  1.66
#> 76             phytoplankton        main  0.13  0.03  0.69
#> 77             phytoplankton interaction  2.35  0.64  8.32
#> 80   microbial_decomposition        main  1.85  0.92  3.57
#> 81   microbial_decomposition interaction  0.65  0.41  1.09
#> 85 macroinvertebrate_feeding        main  2.12  1.04  4.01
#> 86 macroinvertebrate_feeding interaction  0.76  0.49  1.34
```

The effect of imidacloprid under heatwaves is the scenario with both
against the heatwaves alone (`reference`):

``` r

under <- sem_scenarios(fit, scenarios[4, ], reference = scenarios[3, -1],
                       to = c("insects", "copepods"), random = "marginal", n_draws = 400)
under[under$effect == "total", c("to", "ratio", "ratio_lower", "ratio_upper")]
#>         to     ratio ratio_lower ratio_upper
#> 2  insects 0.8457144   0.6611429    1.089379
#> 7 copepods 2.9051872   1.2511682    7.490906
```

## Choices

- **Families.** Counts of individuals take a Poisson or negative
  binomial family; densities, which are counts divided by a volume, a
  gamma family if they are all positive; proportions between 0 and 1 a
  beta family, and presence and absence a binomial one. A group with
  zeros cannot take a gamma family: here the rotifers and ostracods were
  left out. The family is part of the hypothesis, like the paths:
  compare its residuals with the distribution before trusting the
  effects.
- **Causes on their own scale.** A response of another family enters the
  regressions of its effects with its values (individuals, individuals
  per litre), so its coefficient is per individual: with a log link, the
  effect of 100 more insects is $`e^{100\beta}`$.
- **Random intercepts.** `"marginal"` gives effects over the mesocosms
  of the experiment; `"conditional"`, those of a typical mesocosm. With
  a log link the ratios are the same; the differences are not.
- **Simulation.** `n_draws` draws of the coefficients give the
  intervals, and `n_sim` simulated samples the expected values; the same
  random numbers serve every scenario. The intervals include the
  uncertainty of the coefficients, not that of the dispersions, of the
  variances of the random intercepts or of the model itself; residual
  covariances are not simulated.
- **The article.** Hermann et al. (2024) fitted one model at the end of
  the treatment phase with lavaan, with functional feeding groups of
  macroinvertebrates and total zooplankton; this model is another
  hypothesis, on the three samplings of the treatment phase, and its
  results are not theirs.

## References

Brooks ME, Kristensen K, van Benthem KJ, Magnusson A, Berg CW, Nielsen
A, Skaug HJ, Mächler M, Bolker BM (2017). glmmTMB balances speed and
flexibility among packages for zero-inflated generalized linear mixed
modeling. *The R Journal* 9(2), 378–400.
<https://doi.org/10.32614/RJ-2017-066>

Hermann M, Polazzo F, Cherta L, Crettaz-Minaglia M, García-Astillero A,
Peeters ETHM, Rico A, Van den Brink PJ (2024). Combined stress of an
insecticide and heatwaves or elevated temperature induce community and
food web effects in a Mediterranean freshwater ecosystem. *Water
Research* 260, 121903. <https://doi.org/10.1016/j.watres.2024.121903>

Imai K, Keele L, Tingley D (2010). A general approach to causal
mediation analysis. *Psychological Methods* 15(4), 309–334.
<https://doi.org/10.1037/a0020761>

Robins J (1986). A new approach to causal inference in mortality studies
with a sustained exposure period: application to control of the healthy
worker survivor effect. *Mathematical Modelling* 7, 1393–1512.
<https://doi.org/10.1016/0270-0255(86)90088-6>

Schäfer RB, Piggott JJ (2018). Advancing understanding and prediction in
multiple stressor research through a mechanistic basis for null models.
*Global Change Biology* 24, 1817–1826.
<https://doi.org/10.1111/gcb.14073>

Shipley B, Douma JC (2020). Generalized AIC and chi-squared statistics
for path models consistent with directed acyclic graphs. *Ecology*
101(3), e02960. <https://doi.org/10.1002/ecy.2960>
