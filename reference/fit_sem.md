# Fit a structural equation model

`fit_sem()` fits the paths of
[`sem_model()`](https://stable-uv.github.io/cosmet/reference/sem_model.md)
to the data of
[`sem_data()`](https://stable-uv.github.io/cosmet/reference/sem_data.md),
with 'lavaan' (covariance-based, global estimation, the method of Amador
et al. 2024) or 'piecewiseSEM' (one regression per response, local
estimation, which allows a random effect of the mesocosm for repeated
samples and responses that are not normal, such as counts or
proportions).

## Usage

``` r
fit_sem(
  model,
  engine,
  repeated = NULL,
  alpha = 0.05,
  group = NULL,
  family = NULL
)
```

## Arguments

- model:

  The result of
  [`sem_model()`](https://stable-uv.github.io/cosmet/reference/sem_model.md).

- engine:

  No default: `"lavaan"` or `"piecewiseSEM"`.

- repeated:

  How to treat several samples of the same mesocosm (for example days 7
  and 21). Needed when the data have them, no default:

  - `"ignore"`: every row is independent, as in Amador et al. (2024).
    The samples of a mesocosm are not independent, so the standard
    errors and the tests are too optimistic;

  - `"cluster"` (lavaan): standard errors and test statistic robust to
    the dependence within mesocosms (estimator MLR with
    `cluster = "mesocosm"`). With fewer mesocosms than parameters, the
    robust covariance matrix of the estimates is singular (lavaan warns
    that it is not positive definite) and the robust standard errors are
    only approximate;

  - `"random"` (piecewiseSEM): a random intercept for each mesocosm in
    every regression
    ([`nlme::lme()`](https://rdrr.io/pkg/nlme/man/lme.html)).

- alpha:

  Significance level for the column `significant` and the plots (default
  0.05).

- group:

  `NULL` (default: one model for all the samples) or the column that
  splits the samples for a multigroup fit: the column of `by` of
  [`sem_data()`](https://stable-uv.github.io/cosmet/reference/sem_data.md)
  (for example the habitat or the period of the experiment), `"time"` or
  `"treatment"`. The model is fitted to each group, and each regression
  is compared between groups (see *Multigroup models*).

- family:

  `NULL` (default: every response is Gaussian, as in a linear model) or,
  with `engine = "piecewiseSEM"`, the family of some responses: a named
  character vector or list (names: responses; values: `"gaussian"`,
  `"poisson"` or `"negative_binomial"` for counts, `"gamma"` for
  positive values such as densities, `"beta"` for proportions between 0
  and 1, or `"binomial"` for presence and absence). The responses not
  named are Gaussian, and the lags of a response take its family. A
  response of another family must be on its original scale (`NA` in `A`
  of
  [`sem_data()`](https://stable-uv.github.io/cosmet/reference/sem_data.md)).
  See *Generalized models*.

## Value

An object of class `meso_sem`, a list with

- `coefficients`: one row per path, with `from`, `to`, `type`,
  `estimate` (unstandardized, in the units of the data; for responses of
  other families, on the scale of their link), `std_error`, `statistic`,
  `p_value`, `std_estimate` (standardized; for covariances, the residual
  correlation) and `significant`;

- `r2`: R² of each response (`r2`; with random effects, `r2` is the
  marginal R² and `r2_conditional` the conditional one);

- `fit`: the measures of fit (see Details);

- `dsep`: with piecewiseSEM, the tests of the independence claims;

- `vcov`: covariance matrix of the regression coefficients;

- `sds`: the standard deviations of the variables used for the
  standardized coefficients, and `sd_y`: those of the responses (on the
  scale of the link for responses of other families);

- `equations`: with piecewiseSEM, the structural equation of each
  response (coefficients with the intercept and their covariance matrix,
  family, dispersion and standard deviation of the random intercept),
  used by
  [`sem_scenarios()`](https://stable-uv.github.io/cosmet/reference/sem_scenarios.md);

- `model`, `data` (the rows used), `engine`, `object` (the fit of the
  engine, to go on with lavaan or piecewiseSEM), `settings` (with
  `family`, the family of each response) and `diagnostics`.

## Details

**lavaan.** The model is fitted by maximum likelihood with exactly the
paths of `model` (fixed exogenous variables, `fixed.x = TRUE`, and
`auto.cov.y = FALSE`: lavaan otherwise adds covariances among the
responses). Each variable is divided by its standard deviation before
the fit, and the estimates, standard errors and covariances are returned
to the original scale: variables of very different scales keep some
versions of lavaan from converging, and the scaling changes neither the
fit nor the standardized coefficients. `fit` has \\\chi^2\\, its degrees
of freedom and p-value, CFI, TLI, RMSEA (with its 90 % interval), SRMR,
the GFI and AGFI of LISREL (the indices reported by Amador et al. 2024;
lavaan 0.7 calls the former `gfi_lisrel`), AIC and BIC; with
`repeated = "cluster"`, the scaled \\\chi^2\\ and the robust CFI, TLI
and RMSEA (and no GFI or AGFI). The standardized coefficients are those
of lavaan (`std.all`).

**piecewiseSEM.** Each response is regressed on the variables with a
path to it, with [`stats::lm()`](https://rdrr.io/r/stats/lm.html) or,
with `repeated = "random"`,
[`nlme::lme()`](https://rdrr.io/pkg/nlme/man/lme.html) with a random
intercept for each mesocosm, fitted by maximum likelihood. Residual
covariances are correlated errors (`%~~%` of piecewiseSEM); every
response needs at least one regression. `fit` has Fisher's C of the
tests of directed separation (Shipley 2009), the \\\chi^2\\ of the
log-likelihoods of the model and of the saturated model (Shipley and
Douma 2020), with their degrees of freedom and p-values, and AIC. The
standardized coefficients are scaled by the standard deviations of the
data (`standardize = "scale"`).

Rows with an unknown value in a variable of the model are left out
(`diagnostics$dropped`).

## Generalized models

With `family`, each response of another family is a generalized linear
model, or a generalized linear mixed model with `repeated = "random"`,
fitted by maximum likelihood with
[`glmmTMB::glmmTMB()`](https://rdrr.io/pkg/glmmTMB/man/glmmTMB.html)
(Brooks et al. 2017): with a log link for `"poisson"`,
`"negative_binomial"` (variance \\\mu + \mu^2/\theta\\) and `"gamma"`,
and a logit link for `"beta"` and `"binomial"`. Its coefficients are on
the scale of the link: with a log link, one unit more of the cause
multiplies the expected value of the response by \\e^{\beta}\\. A
response of another family that causes others enters their regressions
with its values (the counts themselves, for example), as any other
variable.

The standardized coefficients of these responses use a standard
deviation on the scale of the link, as piecewiseSEM does for the
families it standardizes (Grace et al. 2018): the observed-empirical one
(the standard deviation of the linear predictor divided by the
correlation between the observed and the fitted values; Menard 2011)
and, for `"binomial"`, the latent-theoretical one (with the variance
\\\pi^2/3\\ of the logistic distribution). They describe the paths (for
example in
[`plot_sem()`](https://stable-uv.github.io/cosmet/reference/plot_sem.md));
the effects of the stressors through responses of other families are
simulated by
[`sem_scenarios()`](https://stable-uv.github.io/cosmet/reference/sem_scenarios.md),
since products of coefficients are not effects when the links are not
linear.

With links that are not linear, the test of an independence claim
between two responses depends on which of them is the response of the
test: both tests are done and the smaller p-value is kept
(`conserve = TRUE` of piecewiseSEM), so that the model is not judged
better than either test allows. The \\\chi^2\\ of Shipley and Douma
(2020), whose saturated model depends on the same choice, is then not
given (`NA`); Fisher's C and AIC are. The R² of these responses are
those of piecewiseSEM (from
[`performance::r2()`](https://easystats.github.io/performance/reference/r2.html):
with random intercepts, the marginal and conditional R² of Nakagawa et
al. 2017), and `NA` when they cannot be computed.

## Multigroup models

With `group`, the same paths are fitted to the samples of each group,
and the result (class `meso_sem_multigroup`) has `fits`, the `fit_sem()`
result of each group (for
[`sem_effects()`](https://stable-uv.github.io/cosmet/reference/sem_effects.md),
[`sem_scenarios()`](https://stable-uv.github.io/cosmet/reference/sem_scenarios.md)
or
[`plot_sem()`](https://stable-uv.github.io/cosmet/reference/plot_sem.md));
`coefficients`, those of all the groups with a column `group`;
`differences`, a Wald test of the equality of each regression
coefficient between the groups (the groups are independent samples, so
the covariance of the differences comes from the standard errors of each
group), with `statistic`, `df` (number of groups minus 1) and `p_value`;
and, with lavaan, `test`: the likelihood-ratio test of the model with
all the regression coefficients equal between groups against the model
with them free (`group.equal = "regressions"` of lavaan; scaled with
`repeated = "cluster"`). With many paths and few samples per group, the
tests have little power: a path that does not differ significantly is
not shown to be equal.

## References

Rosseel Y (2012). lavaan: An R package for structural equation modeling.
*Journal of Statistical Software* 48(2), 1–36.
[doi:10.18637/jss.v048.i02](https://doi.org/10.18637/jss.v048.i02)

Lefcheck JS (2016). piecewiseSEM: Piecewise structural equation
modelling in R for ecology, evolution, and systematics. *Methods in
Ecology and Evolution* 7, 573–579.
[doi:10.1111/2041-210X.12512](https://doi.org/10.1111/2041-210X.12512)

Shipley B (2009). Confirmatory path analysis in a generalized multilevel
context. *Ecology* 90, 363–368.
[doi:10.1890/08-1034.1](https://doi.org/10.1890/08-1034.1)

Shipley B, Douma JC (2020). Generalized AIC and chi-squared statistics
for path models consistent with directed acyclic graphs. *Ecology*
101(3), e02960. [doi:10.1002/ecy.2960](https://doi.org/10.1002/ecy.2960)

Brooks ME, Kristensen K, van Benthem KJ, Magnusson A, Berg CW, Nielsen
A, Skaug HJ, Mächler M, Bolker BM (2017). glmmTMB balances speed and
flexibility among packages for zero-inflated generalized linear mixed
modeling. *The R Journal* 9(2), 378–400.
[doi:10.32614/RJ-2017-066](https://doi.org/10.32614/RJ-2017-066)

Menard S (2011). Standards for standardized logistic regression
coefficients. *Social Forces* 89(4), 1409–1428.
[doi:10.1093/sf/89.4.1409](https://doi.org/10.1093/sf/89.4.1409)

Grace JB, Johnson DJ, Lefcheck JS, Byrnes JEK (2018). Quantifying
relative importance: computing standardized effects in models with
binary outcomes. *Ecosphere* 9(6), e02283.
[doi:10.1002/ecs2.2283](https://doi.org/10.1002/ecs2.2283)

Nakagawa S, Johnson PCD, Schielzeth H (2017). The coefficient of
determination R² and intra-class correlation coefficient from
generalized linear mixed-effects models revisited and expanded. *Journal
of the Royal Society Interface* 14, 20170213.
[doi:10.1098/rsif.2017.0213](https://doi.org/10.1098/rsif.2017.0213)

Kline RB (2023). *Principles and Practice of Structural Equation
Modeling*, 5th edition. Guilford Press, New York. ISBN 9781462551910.

Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
fungicide azoxystrobin in two habitats representative of Mediterranean
coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267,
106828.
[doi:10.1016/j.aquatox.2023.106828](https://doi.org/10.1016/j.aquatox.2023.106828)

## See also

[`sem_model()`](https://stable-uv.github.io/cosmet/reference/sem_model.md),
[`prune_sem()`](https://stable-uv.github.io/cosmet/reference/prune_sem.md),
[`sem_effects()`](https://stable-uv.github.io/cosmet/reference/sem_effects.md),
[`sem_scenarios()`](https://stable-uv.github.io/cosmet/reference/sem_scenarios.md),
[`compare_sem()`](https://stable-uv.github.io/cosmet/reference/compare_sem.md),
[`plot_sem()`](https://stable-uv.github.io/cosmet/reference/plot_sem.md).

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
# The final model of Amador et al. (2024)
fit <- fit_sem(sem_model(sd, structure = "none", paths = amador2024_paths()),
               engine = "lavaan", repeated = "ignore")
fit
#> <meso_sem> lavaan, 48 rows (24 mesocosms), repeated samples: ignore
#> Chi-squared = 27.438, df = 19, p = 0.095; CFI = 0.953, RMSEA = 0.096, SRMR = 0.103, GFI = 0.954, AGFI = 0.839
#> Regressions (9), standardized; * p < 0.05:
#>   concentration -> macrozooplankton: -0.52 *
#>   lake -> macrozooplankton: 0.28 *
#>   concentration -> herbivores: -0.39 *
#>   concentration -> detritivores: -0.46 *
#>   lake -> detritivores: -0.71 *
#>   concentration -> decomposition: -0.65 *
#>   lake -> decomposition: 0.36 *
#>   concentration -> periphyton: -0.25 *
#>   lake -> periphyton: 0.43 *
#> Residual covariances: 26 (4 significant: herbivores ~~ periphyton 0.23; herbivores ~~ predators 0.64; macrozooplankton ~~ phytoplankton 0.40; macrozooplankton ~~ microzooplankton 0.48)
summary(fit)
#> Structural equation model (lavaan), 48 rows, repeated samples: ignore
#> 
#> Chi-squared = 27.438, df = 19, p = 0.095; CFI = 0.953, RMSEA = 0.096, SRMR = 0.103, GFI = 0.954, AGFI = 0.839
#> 
#>              from               to       type   estimate std_error statistic
#>     concentration macrozooplankton regression -6.422e-03  1.16e-03    -5.516
#>              lake macrozooplankton regression  5.868e-01  1.95e-01     3.014
#>     concentration       herbivores regression -2.958e-03  7.43e-04    -3.980
#>     concentration     detritivores regression -8.385e-03  1.36e-03    -6.159
#>              lake     detritivores regression -2.154e+00  2.25e-01    -9.558
#>     concentration    decomposition regression -9.184e-05  1.38e-05    -6.678
#>              lake    decomposition regression  8.424e-03  2.29e-03     3.676
#>     concentration       periphyton regression -3.176e-04  1.62e-04    -1.960
#>              lake       periphyton regression  9.258e-02  2.57e-02     3.597
#>  macrozooplankton       herbivores covariance -4.331e-02  6.77e-02    -0.640
#>  macrozooplankton     detritivores covariance -7.476e-02  9.78e-02    -0.764
#>  macrozooplankton    decomposition covariance  1.118e-03  7.95e-04     1.405
#>  macrozooplankton       periphyton covariance -1.191e-02  9.86e-03    -1.208
#>        herbivores     detritivores covariance  8.610e-02  6.78e-02     1.269
#>        herbivores    decomposition covariance  3.691e-04  5.00e-04     0.738
#>        herbivores       periphyton covariance  1.243e-02  6.29e-03     1.975
#>      detritivores    decomposition covariance  4.607e-04  9.13e-04     0.504
#>      detritivores       periphyton covariance  2.828e-04  1.07e-02     0.026
#>     decomposition       periphyton covariance -1.204e-05  1.08e-04    -0.111
#>      detritivores microzooplankton covariance -1.202e-01  9.37e-02    -1.284
#>      detritivores        predators covariance  5.590e-02  7.03e-02     0.795
#>      detritivores    phytoplankton covariance -8.062e-02  1.79e-01    -0.450
#>        herbivores        predators covariance  2.240e-01  5.80e-02     3.864
#>        herbivores microzooplankton covariance -3.313e-02  6.36e-02    -0.521
#>        herbivores    phytoplankton covariance  2.819e-02  1.28e-01     0.220
#>         predators macrozooplankton covariance -1.293e-01  7.29e-02    -1.774
#>         predators microzooplankton covariance -6.666e-02  6.93e-02    -0.963
#>         predators    phytoplankton covariance -9.726e-02  1.34e-01    -0.726
#>  macrozooplankton    phytoplankton covariance  5.140e-01  1.97e-01     2.612
#>  macrozooplankton microzooplankton covariance  3.152e-01  1.03e-01     3.050
#>  microzooplankton    phytoplankton covariance  2.994e-01  1.81e-01     1.656
#>       macrophytes       periphyton covariance -7.190e-04  2.17e-03    -0.332
#>       macrophytes    phytoplankton covariance -9.449e-03  3.28e-02    -0.288
#>       macrophytes       herbivores covariance  1.388e-02  1.03e-02     1.341
#>        periphyton    phytoplankton covariance -3.297e-03  2.02e-02    -0.163
#>   p_value std_estimate significant
#>  3.47e-08       -0.520        TRUE
#>  2.58e-03        0.283        TRUE
#>  6.88e-05       -0.393        TRUE
#>  7.33e-10       -0.463        TRUE
#>  0.00e+00       -0.709        TRUE
#>  2.43e-11       -0.649        TRUE
#>  2.37e-04        0.355        TRUE
#>  5.00e-02       -0.246        TRUE
#>  3.21e-04        0.427        TRUE
#>  5.22e-01       -0.090       FALSE
#>  4.45e-01       -0.111       FALSE
#>  1.60e-01        0.168       FALSE
#>  2.27e-01       -0.152       FALSE
#>  2.04e-01        0.184       FALSE
#>  4.60e-01        0.080       FALSE
#>  4.82e-02        0.228        TRUE
#>  6.14e-01        0.071       FALSE
#>  9.79e-01        0.004       FALSE
#>  9.12e-01       -0.016       FALSE
#>  1.99e-01       -0.188       FALSE
#>  4.27e-01        0.115       FALSE
#>  6.53e-01       -0.065       FALSE
#>  1.11e-04        0.643        TRUE
#>  6.02e-01       -0.072       FALSE
#>  8.25e-01        0.032       FALSE
#>  7.61e-02       -0.258       FALSE
#>  3.36e-01       -0.140       FALSE
#>  4.68e-01       -0.105       FALSE
#>  8.99e-03        0.400        TRUE
#>  2.29e-03        0.478        TRUE
#>  9.77e-02        0.246       FALSE
#>  7.40e-01       -0.047       FALSE
#>  7.73e-01       -0.038       FALSE
#>  1.80e-01        0.148       FALSE
#>  8.71e-01       -0.023       FALSE
#> 
#> R-squared:
#>          variable    r2
#>  macrozooplankton 0.351
#>        herbivores 0.154
#>      detritivores 0.717
#>     decomposition 0.547
#>        periphyton 0.243

# The same model in each habitat, compared
habitat <- unique(data.frame(mesocosm = azoxy$tank, habitat = azoxy$habitat))
sdh <- sem_data(list(totals, functions), by = habitat, times = c(7, 21), A = 1)
links <- data.frame(resource_group = "phytoplankton", consumer_group = "macrozooplankton")
mh <- sem_model(sdh, structure = "foodweb", links = links, direction = "top_down",
                responses = c("phytoplankton", "macrozooplankton", "decomposition"))
fh <- fit_sem(mh, engine = "lavaan", repeated = "ignore", group = "habitat")
fh
#> <meso_sem_multigroup> lavaan, groups by habitat: eutrophic_lake (24 rows), water_spring (24 rows); repeated samples: ignore
#>   eutrophic_lake: Chi-squared = 3.506, df = 2, p = 0.173; CFI = 0.950, RMSEA = 0.177, SRMR = 0.073, GFI = 0.949, AGFI = 0.744
#>   water_spring: Chi-squared = 1.629, df = 2, p = 0.443; CFI = 1.000, RMSEA = 0.000, SRMR = 0.055, GFI = 0.979, AGFI = 0.897
#> Equal regressions in all groups: chi-squared = 1.835, df = 4, p = 0.766
#> Regressions that differ between groups (p < 0.05): none
fh$differences
#>               from               to  statistic df   p_value significant
#> 1    concentration    phytoplankton 0.41272725  1 0.5205885       FALSE
#> 2    concentration macrozooplankton 0.19353306  1 0.6599922       FALSE
#> 3    concentration    decomposition 0.04756966  1 0.8273475       FALSE
#> 4 macrozooplankton    phytoplankton 1.57355337  1 0.2096917       FALSE
```
