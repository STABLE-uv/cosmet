# Effects of combinations of stressors

`sem_scenarios()` gives the effect on each response of changing the
stressors (and covariates) from a reference, such as the control, to the
values of a scenario, such as "insecticide and heatwave": the sum of the
effects of all the variables that change, products included, split into
direct and indirect effects and, with interactions, into the part of the
stressors themselves and that of their products. With a model without
products, it is the sum of the effects of the stressors; with products,
it gives the effect of a stressor at each level of another (conditional
effects) and the departure from the sum of separate effects. With
responses of other families
([`fit_sem()`](https://stable-uv.github.io/cosmet/reference/fit_sem.md),
`family`), the effects are simulated (see *Generalized models*).

## Usage

``` r
sem_scenarios(
  fit,
  scenarios,
  reference = NULL,
  to = NULL,
  n_draws = NULL,
  level = 0.95,
  seed = 1,
  random = NULL,
  n_sim = 1000
)
```

## Arguments

- fit:

  A
  [`fit_sem()`](https://stable-uv.github.io/cosmet/reference/fit_sem.md)
  result (of one model, or multigroup: then the effects in each group,
  with a column `group`).

- scenarios:

  A data frame with one row per scenario, an optional column `scenario`
  with its name, and the values of some stressors or covariates as they
  were given to
  [`sem_data()`](https://stable-uv.github.io/cosmet/reference/sem_data.md)
  (`settings$terms`): numbers, or levels of a categorical one (such as
  `"heatwave"`). The others keep their values of `reference`.

- reference:

  `NULL` (default: 0 for numeric stressors and covariates, the first
  level for categorical ones, as in
  [`sem_data()`](https://stable-uv.github.io/cosmet/reference/sem_data.md))
  or a data frame with one row and the values of some of them.

- to:

  `NULL` (default: every response that the changes reach) or the names
  of the responses.

- n_draws:

  Number of Monte Carlo draws of the coefficients (default `NULL`:
  10000, or 1000 with responses of other families, whose effects are
  simulated).

- level:

  Level of the confidence intervals (default 0.95).

- seed:

  Seed of the draws (default 1; `NULL` uses the current random stream).
  The random stream of the session is restored afterwards.

- random:

  With responses of other families and random intercepts
  (`repeated = "random"` in
  [`fit_sem()`](https://stable-uv.github.io/cosmet/reference/fit_sem.md)),
  no default: `"marginal"` (the expected values average over mesocosms:
  the random intercepts of the simulated samples are drawn from their
  normal distribution) or `"conditional"` (a mesocosm whose random
  intercepts are 0). Otherwise not used.

- n_sim:

  With responses of other families: the number of simulated samples
  (default 1000; the rows of the data are repeated until there are at
  least that many). Otherwise not used.

## Value

A data frame with one row per scenario, response and type of effect, and
the columns `scenario`, `to`, `effect` (`"direct"`, `"indirect"`,
`"total"` and, when a product of stressors changes, `"main"` (the part
of the total effect from the stressors themselves) and `"interaction"`
(the part from their products), which add up to the total), `estimate`
(change of the response on the scale of the data), `lower`, `upper`,
`std_estimate`, `std_lower`, `std_upper` (in standard deviations of the
response), `level`, `interval`, `method` and `uncertainty`. With
responses of other families, `estimate` is the change of the expected
value of the response, and the columns `ratio`, `ratio_lower` and
`ratio_upper` give it as a ratio (`NA` for Gaussian responses); `method`
is `"g_computation"`. The attribute `changes` has the change of each
exogenous variable in each scenario; with responses of other families,
the attribute `expected` has the expected value of each response in the
reference and in each scenario.

## Details

With \\\Delta x_j\\ the change of the exogenous variable \\j\\
(stressors, indicators of categorical stressors, products and
covariates) between the reference and the scenario, and \\T\_{yj}\\ its
total effect on the response \\y\\ (the sum over all the paths from
\\j\\ to \\y\\ of the products of their coefficients; Bollen 1987), the
effect of the scenario is \\\sum_j T\_{yj} \Delta x_j\\; the direct and
indirect effects use the direct coefficients and the rest. A product of
stressors changes by the product of their values: in a factorial design
with indicators, it changes only in the scenario with both, so the
effect of a stressor in the presence of another (a conditional effect,
Preacher et al. 2007) is a scenario with both minus a scenario with the
other alone (give the latter as `reference`). The intervals are Monte
Carlo intervals, as in
[`sem_effects()`](https://stable-uv.github.io/cosmet/reference/sem_effects.md).

On the scale of the data, the part `"interaction"` is the departure from
the sum of the separate effects; with responses transformed with \\\ln(A
x + 1)\\, a sum on that scale is a product on the scale of the counts,
so it is the departure from multiplicative effects (Schäfer and Piggott
2018).

## Generalized models

With responses of other families, the expected value of a response is
not linear in its causes, so the effects depend on the levels of the
variables and are not products of coefficients. They are simulated with
the structural equations of the fit (the parametric g-formula; Robins
1986), as Imai et al. (2010) do for mediation with non-linear models.
Each simulated sample is a row of the data with the stressors and
covariates of the scenario (covariates that neither `scenarios` nor
`reference` give keep their observed values, so the effects average over
them, for example over sampling days); its responses are computed in the
order of the paths: the expected value of each from its causes, and, for
a response that causes others, a value drawn from its distribution (with
its dispersion), which its effects use. The total effect compares the
mean expected value of a response in the scenario with that in the
reference; the direct effect changes the stressors of the response but
gives its causes their values in the reference (the natural direct
effect of Pearl 2001), and the indirect effect is the rest. As
differences they add up to the total and as ratios they multiply to it;
the logarithm of a ratio is a change on the log scale, close in meaning
to an effect in a linear model of \\\ln(A x + 1)\\. The part
`"interaction"` compares the scenario with the same scenario whose
products of stressors keep their values in the reference.

With random intercepts, `random` chooses between the expected values
over mesocosms (population-averaged) and those of a mesocosm with an
average intercept (subject-specific; Zeger et al. 1988): with a log link
the ratios are the same and the differences are not. The same uniform
numbers serve every scenario and every draw of the coefficients, so the
Monte Carlo error of the simulation shifts all of them alike and the
intervals show the uncertainty of the coefficients (fixed effects; the
dispersions and the variances of the random intercepts are taken as
known). Residual covariances are not simulated: the responses of a
sample are drawn independently given their causes.

## References

Bollen KA (1987). Total, direct, and indirect effects in structural
equation models. *Sociological Methodology* 17, 37–69.
[doi:10.2307/271028](https://doi.org/10.2307/271028)

Imai K, Keele L, Tingley D (2010). A general approach to causal
mediation analysis. *Psychological Methods* 15(4), 309–334.
[doi:10.1037/a0020761](https://doi.org/10.1037/a0020761)

Pearl J (2001). Direct and indirect effects. In *Proceedings of the
Seventeenth Conference on Uncertainty in Artificial Intelligence*,
411–420. Morgan Kaufmann, San Francisco.
[doi:10.48550/arXiv.1301.2300](https://doi.org/10.48550/arXiv.1301.2300)

Preacher KJ, Rucker DD, Hayes AF (2007). Addressing moderated mediation
hypotheses: theory, methods, and prescriptions. *Multivariate Behavioral
Research* 42, 185–227.
[doi:10.1080/00273170701341316](https://doi.org/10.1080/00273170701341316)

Robins J (1986). A new approach to causal inference in mortality studies
with a sustained exposure period: application to control of the healthy
worker survivor effect. *Mathematical Modelling* 7, 1393–1512.
[doi:10.1016/0270-0255(86)90088-6](https://doi.org/10.1016/0270-0255%2886%2990088-6)

Schäfer RB, Piggott JJ (2018). Advancing understanding and prediction in
multiple stressor research through a mechanistic basis for null models.
*Global Change Biology* 24, 1817–1826.
[doi:10.1111/gcb.14073](https://doi.org/10.1111/gcb.14073)

Zeger SL, Liang KY, Albert PS (1988). Models for longitudinal data: a
generalized estimating equation approach. *Biometrics* 44(4), 1049–1060.
[doi:10.2307/2531734](https://doi.org/10.2307/2531734)

## See also

[`sem_data()`](https://stable-uv.github.io/cosmet/reference/sem_data.md)
(`interactions`),
[`sem_effects()`](https://stable-uv.github.io/cosmet/reference/sem_effects.md).

## Examples

``` r
comm <- c(phytoplankton = "phytoplankton", zooplankton = "zooplankton")
data_list <- lapply(comm, function(cm) {
  meso_data(subset(multistress, community == cm), treatment_col = "treatment",
            control = "C", zero_fill = FALSE)
})
rules <- list(phytoplankton = rule_community("phytoplankton"),
              zooplankton = rule_size(0.005, c("microzooplankton", "macrozooplankton")))
groups <- assign_groups(multistress_traits, rules)
totals <- group_totals(data_list, groups, measure = "abundance")
stressors <- unique(multistress[c("treatment", "insecticide", "temperature")])
sd <- sem_data(totals, exposure = stressors, interactions = TRUE, times = 21, A = 1)
links <- data.frame(resource = c("phytoplankton", "microzooplankton"),
                    consumer = "macrozooplankton")
fit <- fit_sem(sem_model(sd, structure = "foodweb", links = links,
                         direction = "top_down"), engine = "lavaan")
sc <- data.frame(scenario = c("insecticide", "heatwave", "both"),
                 insecticide = c(1, 0, 1),
                 temperature = c("ambient", "heatwave", "heatwave"))
e <- sem_scenarios(fit, sc, to = "macrozooplankton", n_draws = 2000)
e[, c("scenario", "effect", "estimate", "lower", "upper")]
#>      scenario      effect   estimate     lower         upper
#> 1 insecticide      direct -2.4525375 -3.166634 -1.7730293770
#> 2 insecticide       total -2.4525375 -3.166634 -1.7730293770
#> 3    heatwave      direct -0.7096203 -1.412785  0.0002288331
#> 4    heatwave       total -0.7096203 -1.412785  0.0002288331
#> 5        both      direct -3.6494104 -4.324097 -2.9531842745
#> 6        both       total -3.6494104 -4.324097 -2.9531842745
#> 7        both        main -3.1621578 -4.384811 -1.9463469595
#> 8        both interaction -0.4872526 -1.447847  0.5237363642
# The insecticide under heatwaves: both minus heatwave alone
sem_scenarios(fit, sc[3, ], reference = sc[2, -1], to = "macrozooplankton",
              n_draws = 2000)[, c("effect", "estimate", "lower", "upper")]
#>        effect   estimate     lower      upper
#> 1      direct -2.9397901 -3.645869 -2.2627839
#> 2       total -2.9397901 -3.645869 -2.2627839
#> 3        main -2.4525375 -3.166634 -1.7730294
#> 4 interaction -0.4872526 -1.447847  0.5237364
```
