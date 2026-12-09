# Structural equation models: direct and indirect effects

A chemical that kills the grazers of a mesocosm can make the algae grow:
an indirect effect, carried by the food web. The tests of each taxon
against the control and the principal response curves show where the
communities changed, but not through which paths. Structural equation
models (SEM) write those paths as a set of regressions and estimate how
much of the effect of the exposure on each group is direct and how much
goes through other groups.

Amador et al. (2024) fitted such a model to their azoxystrobin
experiment with the R package ‘lavaan’: six trophic groups and three
functional endpoints, the azoxystrobin concentration and the habitat
(eutrophic lake or water spring). This vignette reproduces their model
and then builds one from the food web, with the sizes and diets of the
taxa estimated by the R packages ‘bmassa’ and ‘bwebs’.

``` r

library(cosmet)
```

## Data

The counts of the three communities are in `azoxy` and the functional
endpoints (organic matter decomposition, periphyton colonisation and
macrophyte growth) in `azoxy_functions`. Each goes into its own
[`meso_data()`](https://stable-uv.github.io/cosmet/reference/meso_data.md)
object, with its unit:

``` r

community <- function(name, unit) {
  meso_data(subset(azoxy, community == name), mesocosm_col = "tank", time_col = "day",
            treatment_col = "concentration", concentration_col = "concentration",
            value_col = "abundance", control = "0", zero_fill = FALSE, unit = unit,
            applications = c(0, 14))
}
communities <- list(phytoplankton = community("phytoplankton", "cells/mL"),
                    zooplankton = community("zooplankton", "individuals/L"),
                    macroinvertebrates = community("macroinvertebrates",
                                                   "individuals/sample"))
functions <- meso_data(azoxy_functions, mesocosm_col = "tank", time_col = "day",
                       treatment_col = "concentration", concentration_col = "concentration",
                       taxon_col = "endpoint", control = "0", zero_fill = FALSE,
                       applications = c(0, 14))
```

The habitat is a covariate of each mesocosm, coded 1 for the eutrophic
lake and 0 for the water spring:

``` r

habitat <- unique(azoxy[c("tank", "habitat")])
lake <- data.frame(mesocosm = habitat$tank,
                   lake = as.numeric(habitat$habitat == "eutrophic_lake"))
```

## Trophic groups

The article does not list the taxa of each group. `amador2024_groups`
has them, recovered from the totals of the table of its model:

``` r

table(amador2024_groups$community, amador2024_groups$group)
#>                     
#>                      detritivores herbivores macrozooplankton microzooplankton
#>   macroinvertebrates            2         18                0                0
#>   phytoplankton                 0          0                0                0
#>   zooplankton                   0          0               15               19
#>                     
#>                      phytoplankton predators
#>   macroinvertebrates             0         9
#>   phytoplankton                 45         0
#>   zooplankton                    0         0
```

The microzooplankton are the rotifers, the copepod nauplii, *Hydra* and
the ciliate *Vorticella*; the macrozooplankton, the cladocerans,
copepods and ostracods. Among the macroinvertebrates, only the shrimp
*Dugastella valentina* and the amphipod *Echinogammarus* were
detritivores and the predators were the dragonflies, damselflies, water
beetles, *Notonecta* and Gerridae; every other taxon counted as a
herbivore.

[`assign_groups()`](https://stable-uv.github.io/cosmet/reference/assign_groups.md)
gives these groups from the traits of the taxa instead, with the rules
of
[`amador2024_rules()`](https://stable-uv.github.io/cosmet/reference/group_rules.md):
the zooplankton by size, and the macroinvertebrates by the type of
resource that makes the largest part of their diet. `azoxy_traits` has
the typical mass of an individual of each taxon (from ‘bmassa’) and its
diet profile (from ‘bwebs’). In wet mass, the largest rotifer
(*Euchlanis*, 0.002 mg) and the smallest cladoceran (*Pleuroxus*, 0.015
mg) leave a gap, and 0.005 mg separates them. *Vorticella* has no mass
and is given its group by hand:

``` r

groups <- assign_groups(azoxy_traits, amador2024_rules(size_threshold = 0.005, min_share = 0),
                        manual = data.frame(community = "zooplankton", taxon = "Vorticella",
                                            group = "microzooplankton"))
table(groups$group, groups$basis)
#>                   
#>                    community diet manual size
#>   detritivores             0    3      0    0
#>   herbivores               0    9      0    0
#>   macrozooplankton         0    0      0   16
#>   microzooplankton         0    0      1   17
#>   phytoplankton           45    0      0    0
#>   predators                0   17      0    0
```

The groups from the traits differ from those of the article for a few
taxa:

``` r

m <- merge(groups, amador2024_groups, by = c("community", "taxon"), suffixes = c("", "_2024"))
m <- m[m$group != m$group_2024, c("taxon", "group_2024", "group", "animal", "plant", "detritus")]
m[order(m$group_2024, m$taxon), ]
#>                   taxon       group_2024            group     animal      plant
#> 10 Dugastella valentina     detritivores        predators 0.44125641 0.35155562
#> 13       Echinogammarus     detritivores        predators 0.38406153 0.36145192
#> 8             Corixidae       herbivores        predators 0.69150115 0.03410462
#> 17            Hirudinea       herbivores        predators 0.61649179 0.18375034
#> 18          Hydracarina       herbivores        predators 1.00000000 0.00000000
#> 19 Hydroglyphus geminus       herbivores        predators 0.81563254 0.04490436
#> 20        Lumbriculidae       herbivores     detritivores 0.29368442 0.25640638
#> 22           Micronecta       herbivores        predators 0.53944208 0.13641846
#> 24       Orthocladineae       herbivores     detritivores 0.12183618 0.42495656
#> 26          Tanytarsini       herbivores     detritivores 0.02215203 0.44090119
#> 28            Tipulidae       herbivores        predators 0.36732743 0.34255899
#> 90                Hydra microzooplankton macrozooplankton         NA         NA
#>     detritus
#> 10 0.2071880
#> 13 0.2544865
#> 8  0.2743942
#> 17 0.1997579
#> 18 0.0000000
#> 19 0.1394631
#> 20 0.4499092
#> 22 0.3241395
#> 24 0.4532073
#> 26 0.5369468
#> 28 0.2901136
#> 90        NA
```

*Hydra* is larger than the cladocerans. Leeches, water mites,
*Hydroglyphus*, the water boatmen (Corixidae and *Micronecta*) and
Tipulidae have animals as the largest part of their diet, and
Lumbriculidae and two groups of chironomids (Orthocladiinae and
Tanytarsini), detritus. *Echinogammarus* and *Dugastella* have mixed
diets in the registries of ‘bwebs’, with animals as their largest share:
`min_share` can leave such taxa without a group (for example
`min_share = 2/3`), to be given by hand in `manual`. On the other hand,
the diet of plants that ‘bwebs’ gives to the planarian *Dugesia* is
doubtful. These choices change the totals of the groups, so they are
part of the hypothesis of the model.

## The model of Amador et al. (2024)

[`group_totals()`](https://stable-uv.github.io/cosmet/reference/group_totals.md)
adds up the abundance of the taxa of each group in each sample, and
[`sem_data()`](https://stable-uv.github.io/cosmet/reference/sem_data.md)
joins the totals, the endpoints and the covariate on days 7 and 21,
transformed with $`\ln(x + 1)`$ as in the article. The nominal
concentration, in µg/L and linear scale, is the exposure:

``` r

totals <- group_totals(communities, amador2024_groups, measure = "abundance")
sd24 <- sem_data(list(totals, functions), covariates = lake, times = c(7, 21), A = 1)
sd24
#> <meso_sem_data>
#> 48 samples (24 mesocosms; times 7, 21)
#> Exposure: concentration
#> Covariates: lake
#> Responses (9): herbivores, detritivores, predators, phytoplankton, microzooplankton, macrozooplankton, decomposition, macrophytes, periphyton
#> Transformation: ln(x + 1)
```

The final model of the article kept nine regressions and 26 residual
covariances among the responses
([`amador2024_paths()`](https://stable-uv.github.io/cosmet/reference/amador2024_paths.md)).
It is fitted with lavaan:

``` r

m24 <- sem_model(sd24, structure = "none", paths = amador2024_paths())
f24 <- fit_sem(m24, engine = "lavaan", repeated = "ignore")
f24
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
```

These are the fit and the standardized coefficients of Figure 7 of the
article: $`\chi^2`$ = 27.43 with 19 degrees of freedom (27.44 here,
because the counts of `azoxy` are rounded to one decimal), SRMR 0.10,
RMSEA 0.10, GFI 0.954, CFI 0.953 and AGFI 0.839. The effect of the
habitat on decomposition is positive: decomposition was faster in the
eutrophic-lake mesocosms (0.108 against 0.098 g/day on days 7 and 21);
Figure 7 of the article gives it a negative sign. The path from
azoxystrobin to periphyton is at the limit of significance (p = 0.050)
and was not drawn in the article.

``` r

plot_sem(f24, labels = c(concentration = "Azoxystrobin", lake = "Eutrophic lake"))
```

![Path diagram of the final model of Amador et al. (2024): azoxystrobin
lowers macrozooplankton, herbivores, detritivores, decomposition and
periphyton; the eutrophic lake raises macrozooplankton, decomposition
and periphyton and lowers detritivores; herbivores covary with predators
and periphyton, and macrozooplankton with micro- and
phytoplankton](sem_files/figure-html/unnamed-chunk-10-1.png)

Three details of this model are worth knowing:

- The script of the article wrote 20 covariances; lavaan adds by default
  the covariances among the dependent variables of its regressions, and
  the model that was fitted had 26.
  [`fit_sem()`](https://stable-uv.github.io/cosmet/reference/fit_sem.md)
  fits exactly the paths it is given.
- The final model is not what a rule gives: it kept the path from
  azoxystrobin to periphyton (p = 0.051 in the saturated model) and left
  out the one to microzooplankton (p = 0.030).
- lavaan 0.7 and later call `gfi` another index;
  [`fit_sem()`](https://stable-uv.github.io/cosmet/reference/fit_sem.md)
  gives the GFI of LISREL, the one of the article.

### The procedure of the Methods

The article started from a saturated model (the concentration and the
habitat affect every response, and all the responses covary) and removed
the paths that were not significant.
[`prune_sem()`](https://stable-uv.github.io/cosmet/reference/prune_sem.md)
removes them one at a time, the least significant first:

``` r

fs <- fit_sem(sem_model(sd24, structure = "saturated"), engine = "lavaan",
              repeated = "ignore")
fp <- prune_sem(fs)
fp$pruning
#>    step          from               to    p_value
#> 1     1 concentration      macrophytes 0.94463685
#> 2     2          lake microzooplankton 0.80314478
#> 3     3          lake    phytoplankton 0.62400963
#> 4     4 concentration    phytoplankton 0.59577607
#> 5     5          lake        predators 0.38179810
#> 6     6          lake       herbivores 0.49818077
#> 7     7 concentration        predators 0.35981888
#> 8     8          lake      macrophytes 0.21568659
#> 9     9 concentration       periphyton 0.07431383
#> 10   10 concentration microzooplankton 0.09149248
```

Eight regressions remain, with all the covariances. A model chosen by
its p-values in the same data that then judge its fit is a description
of these data: its fit indices look better than they would on new data.

### Repeated samples

Days 7 and 21 are two samples of the same 24 mesocosms, and the model
treats them as 48 independent rows. `repeated = "cluster"` asks lavaan
for standard errors and a test statistic robust to the dependence within
mesocosms:

``` r

f24c <- suppressWarnings(fit_sem(m24, engine = "lavaan", repeated = "cluster"))
cbind(f24$coefficients[1:9, c("from", "to")],
      p_ignore = signif(f24$coefficients$p_value[1:9], 2),
      p_cluster = signif(f24c$coefficients$p_value[1:9], 2))
#>            from               to p_ignore p_cluster
#> 1 concentration macrozooplankton  3.5e-08   1.2e-10
#> 2          lake macrozooplankton  2.6e-03   7.5e-05
#> 3 concentration       herbivores  6.9e-05   1.8e-04
#> 4 concentration     detritivores  7.3e-10   1.3e-04
#> 5          lake     detritivores  0.0e+00   1.7e-12
#> 6 concentration    decomposition  2.4e-11   0.0e+00
#> 7          lake    decomposition  2.4e-04   2.1e-04
#> 8 concentration       periphyton  5.0e-02   5.6e-02
#> 9          lake       periphyton  3.2e-04   2.5e-04
```

The p-values of the regressions barely change (the path to periphyton
stays at the limit, now p = 0.056), but the scaled $`\chi^2`$ rejects
the model (p = 0.03). With 24 mesocosms and more parameters than that,
the robust covariance matrix of the estimates is singular (lavaan warns
about it, silenced here) and these standard errors are approximate.
Random effects of the mesocosm, in the next section, are the
alternative.

## A model from the food web

Instead of letting every group covary with every other and removing
paths, the paths among groups can be written from the food web, before
looking at the data. Such a model has degrees of freedom: it can be
tested.

`azoxy_links` holds the potential trophic links among the taxa from the
metaweb of ‘bwebs’ (who could eat whom, according to published records).
[`group_links()`](https://stable-uv.github.io/cosmet/reference/group_links.md)
summarises them between groups:

``` r

gl <- group_links(azoxy_links, groups)
head(gl[order(-gl$prop_consumers), ], 8)
#>      resource_group   consumer_group n_links n_consumers consumers_in_group
#> 11    phytoplankton       herbivores     146           9                  9
#> 17    phytoplankton     detritivores      51           3                  3
#> 26       herbivores        predators      83          17                 17
#> 27     detritivores        predators      44          17                 17
#> 1     phytoplankton microzooplankton     160          17                 18
#> 6     phytoplankton macrozooplankton     352          15                 16
#> 28        predators        predators     154          15                 17
#> 25 macrozooplankton        predators     140          13                 17
#>    prop_consumers n_resources resources_in_group prop_resources within
#> 11      1.0000000          25                 45      0.5555556  FALSE
#> 17      1.0000000          23                 45      0.5111111  FALSE
#> 26      1.0000000           9                  9      1.0000000  FALSE
#> 27      1.0000000           3                  3      1.0000000  FALSE
#> 1       0.9444444          33                 45      0.7333333  FALSE
#> 6       0.9375000          35                 45      0.7777778  FALSE
#> 28      0.8823529          16                 17      0.9411765   TRUE
#> 25      0.7647059          15                 16      0.9375000  FALSE
```

Potential links join almost every pair of groups, so a threshold is part
of the hypothesis. Here, a link is kept when at least half of the taxa
of the consumer group eat at least one taxon of the resource group and
at least half of the taxa of the resource group are eaten:

``` r

links <- gl[gl$prop_consumers >= 0.5 & gl$prop_resources >= 0.5 & !gl$within,
            c("resource_group", "consumer_group")]
links
#>      resource_group   consumer_group
#> 1     phytoplankton microzooplankton
#> 6     phytoplankton macrozooplankton
#> 7  microzooplankton macrozooplankton
#> 11    phytoplankton       herbivores
#> 17    phytoplankton     detritivores
#> 19 macrozooplankton     detritivores
#> 25 macrozooplankton        predators
#> 26       herbivores        predators
#> 27     detritivores        predators
```

The groups are now measured as biomass: the abundance of each taxon
times its mass. *Vorticella*, “Coccal colony” and *Pleurogyra* have no
mass and are left out (less than 0.1 % of the phytoplankton and 1.7 % of
the zooplankton counts):

``` r

no_mass <- azoxy_traits[is.na(azoxy_traits$mass), c("community", "taxon")]
groups_b <- groups
groups_b$group[paste(groups_b$community, groups_b$taxon) %in%
                 paste(no_mass$community, no_mass$taxon)] <- NA
totals_b <- suppressWarnings(
  group_totals(communities, groups_b, measure = "biomass",
               masses = azoxy_traits[c("community", "taxon", "mass")], mass_unit = "mg"))
unique(totals_b[c("community", "unit")])
#>              community      unit
#> 1   macroinvertebrates mg/sample
#> 361      phytoplankton     mg/mL
#> 481        zooplankton      mg/L
sdb <- sem_data(list(totals_b, functions), covariates = lake, times = c(7, 21), A = 1)
```

The model lets the exposure and the habitat affect every response, the
consumers affect their resources (`"top_down"`, as when grazers are
released from their predators) and, as hypotheses for the endpoints, the
detritivores affect decomposition and the herbivores the periphyton:

``` r

mfw <- sem_model(sdb, structure = "foodweb", direction = "top_down", links = links,
                 paths = data.frame(from = c("detritivores", "herbivores"),
                                    to = c("decomposition", "periphyton")))
mfw
#> <meso_sem_model>
#> Structure: foodweb (top_down)
#> Exogenous: concentration, lake
#> Responses (9): herbivores, detritivores, predators, phytoplankton, microzooplankton, macrozooplankton, decomposition, macrophytes, periphyton
#> Paths: 29 regressions (18 exogenous, 9 foodweb, 2 user), 0 residual covariances
#> Degrees of freedom (covariance-based fit): 25
```

With piecewiseSEM, each response is a regression with a random intercept
for each mesocosm, which accounts for the two samples of every mesocosm:

``` r

ffw <- fit_sem(mfw, engine = "piecewiseSEM", repeated = "random")
ffw
#> <meso_sem> piecewiseSEM, 48 rows (24 mesocosms), repeated samples: random
#> Fisher's C = 63.803, df = 50, p = 0.091; chi-squared = 36.217, df = 25, p = 0.068; AIC = -687.867
#> Regressions (29), standardized; * p < 0.05:
#>   concentration -> herbivores: -0.12
#>   lake -> herbivores: 0.07
#>   concentration -> detritivores: -0.07
#>   lake -> detritivores: 0.08
#>   concentration -> predators: -0.37 *
#>   lake -> predators: 0.16
#>   concentration -> phytoplankton: 0.14
#>   lake -> phytoplankton: -0.03
#>   concentration -> microzooplankton: -0.05
#>   lake -> microzooplankton: -0.07
#>   concentration -> macrozooplankton: -0.42 *
#>   lake -> macrozooplankton: 0.22
#>   concentration -> decomposition: -0.64 *
#>   lake -> decomposition: 0.37 *
#>   concentration -> macrophytes: -0.01
#>   lake -> macrophytes: -0.14
#>   concentration -> periphyton: -0.22
#>   lake -> periphyton: 0.45 *
#>   microzooplankton -> phytoplankton: -0.11
#>   macrozooplankton -> phytoplankton: 0.64 *
#>   macrozooplankton -> microzooplankton: 0.30
#>   herbivores -> phytoplankton: -0.03
#>   detritivores -> phytoplankton: -0.08
#>   detritivores -> macrozooplankton: -0.07
#>   predators -> macrozooplankton: -0.16
#>   predators -> herbivores: 0.36 *
#>   predators -> detritivores: -0.24
#>   detritivores -> decomposition: -0.10
#>   herbivores -> periphyton: 0.07
```

Fisher’s C (p = 0.09) and the $`\chi^2`$ of the log-likelihoods (p =
0.07) do not reject the model. The tests of directed separation say
which missing paths the data would want:

``` r

head(ffw$dsep[order(ffw$dsep$p_value), ], 3)
#>                                   claim test df statistic    p_value
#> 8  macrozooplankton ~ macrophytes + ... coef 21  2.457418 0.02277406
#> 23  phytoplankton ~ decomposition + ... coef 19 -1.883113 0.07508699
#> 6        herbivores ~ macrophytes + ... coef 22  1.820264 0.08235169
```

Macrozooplankton and macrophyte growth are related beyond what the model
explains (p = 0.02): the macrophytes may give the cladocerans refuge, a
path that is not trophic.

``` r

plot_sem(ffw, labels = c(concentration = "Azoxystrobin", lake = "Eutrophic lake"))
```

![Path diagram of the food-web model: azoxystrobin lowers
macrozooplankton, predators and decomposition; the eutrophic lake raises
decomposition and periphyton; macrozooplankton relate positively to
phytoplankton and predators to
herbivores](sem_files/figure-html/unnamed-chunk-19-1.png)

### Direct and indirect effects

[`sem_effects()`](https://stable-uv.github.io/cosmet/reference/sem_effects.md)
splits the effect of the exposure on each group into the direct effect,
the effect along each indirect path and their sums, with Monte Carlo
intervals:

``` r

eff <- sem_effects(ffw, from = "concentration", n_draws = 10000, seed = 1)
e <- eff[eff$to == "phytoplankton" & eff$effect != "path", ]
cbind(e[c("effect")], round(e[c("std_estimate", "std_lower", "std_upper")], 3))
#>      effect std_estimate std_lower std_upper
#> 36   direct        0.144    -0.120     0.396
#> 50 indirect       -0.206    -0.436    -0.013
#> 51    total       -0.062    -0.363     0.226
p <- eff[eff$to == "phytoplankton" & eff$effect == "path", ]
p <- p[order(abs(p$std_estimate), decreasing = TRUE), ][1:3, ]
cbind(p["path"], round(p[c("std_estimate", "std_lower", "std_upper")], 2))
#>                                                                      path
#> 39                     concentration -> macrozooplankton -> phytoplankton
#> 45        concentration -> predators -> macrozooplankton -> phytoplankton
#> 42 concentration -> macrozooplankton -> microzooplankton -> phytoplankton
#>    std_estimate std_lower std_upper
#> 39        -0.27     -0.50     -0.08
#> 45         0.04     -0.03      0.14
#> 42         0.01     -0.02      0.07
```

Azoxystrobin had no clear direct effect on the phytoplankton biomass,
but a negative indirect one, almost all of it through the
macrozooplankton: the fungicide reduced the macrozooplankton, and the
macrozooplankton and the phytoplankton rose and fell together. The
interval of the sum of the indirect paths barely excludes zero; that of
the path through the macrozooplankton does so clearly. A positive path
from consumers to their resources is not the signature of grazing (which
would be negative); it says that both moved together, which the
bottom-up direction describes as food supply. The top-down model fits
slightly better (an AIC lower by one unit, and the $`\chi^2`$ of the
bottom-up model is significant at 0.05), but such a small difference
does not separate the two hypotheses:

``` r

mbu <- sem_model(sdb, structure = "foodweb", direction = "bottom_up", links = links,
                 paths = data.frame(from = c("detritivores", "herbivores"),
                                    to = c("decomposition", "periphyton")))
fbu <- fit_sem(mbu, engine = "piecewiseSEM", repeated = "random")
rbind(top_down = ffw$fit, bottom_up = fbu$fit)[, c("fisher_c", "fisher_p", "chisq",
                                                     "p_value", "aic")]
#>           fisher_c fisher_p  chisq p_value      aic
#> top_down    63.803    0.091 36.217   0.068 -687.867
#> bottom_up   66.868    0.056 38.764   0.039 -686.916
```

## Choices

- **Groups**: as in the article (`amador2024_groups`), from traits
  ([`assign_groups()`](https://stable-uv.github.io/cosmet/reference/assign_groups.md)
  with
  [`amador2024_rules()`](https://stable-uv.github.io/cosmet/reference/group_rules.md)
  or other rules), or any table of taxa and groups.
- **Measure**: abundance, as in the article, or biomass, which weighs a
  copepod more than a rotifer
  ([`group_totals()`](https://stable-uv.github.io/cosmet/reference/group_totals.md)).
- **Exposure**: the nominal concentration in linear scale, as in the
  article, gives most weight to the highest treatment; a logarithmic
  scale or the time-weighted average concentrations of
  [`calc_twa()`](https://stable-uv.github.io/cosmet/reference/calc_twa.md)
  can be given as a table in `sem_data(exposure = )`.
- **Structure**: the saturated model and its pruning describe the data;
  a model written from the food web can be tested. Its links and
  direction are hypotheses.
- **Repeated samples**: independent rows (as in the article), robust
  standard errors by mesocosm (lavaan) or random intercepts
  (piecewiseSEM).

[`vignette("sem-designs")`](https://stable-uv.github.io/cosmet/articles/sem-designs.md)
applies the same functions to other designs: several stressors in a
factorial design and their interactions, groups by size classes or
functional feeding groups, paths with a delay between samples,
comparisons of models and of periods of the experiment.
[`vignette("sem-glmm")`](https://stable-uv.github.io/cosmet/articles/sem-glmm.md)
fits counts, densities and proportions with their own distributions, on
the insecticide and temperature experiment of Hermann et al. (2024), and
simulates their direct and indirect effects.

## References

Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
fungicide azoxystrobin in two habitats representative of Mediterranean
coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267,
106828. <https://doi.org/10.1016/j.aquatox.2023.106828>

Bollen KA (1987). Total, direct, and indirect effects in structural
equation models. *Sociological Methodology* 17, 37–69.
<https://doi.org/10.2307/271028>

Kline RB (2023). *Principles and Practice of Structural Equation
Modeling*, 5th edition. Guilford Press, New York.

Lefcheck JS (2016). piecewiseSEM: Piecewise structural equation
modelling in R for ecology, evolution, and systematics. *Methods in
Ecology and Evolution* 7, 573–579.
<https://doi.org/10.1111/2041-210X.12512>

Preacher KJ, Selig JP (2012). Advantages of Monte Carlo confidence
intervals for indirect effects. *Communication Methods and Measures* 6,
77–98. <https://doi.org/10.1080/19312458.2012.679848>

Rosseel Y (2012). lavaan: An R package for structural equation modeling.
*Journal of Statistical Software* 48(2), 1–36.
<https://doi.org/10.18637/jss.v048.i02>

Shipley B (2009). Confirmatory path analysis in a generalized multilevel
context. *Ecology* 90, 363–368. <https://doi.org/10.1890/08-1034.1>

Shipley B, Douma JC (2020). Generalized AIC and chi-squared statistics
for path models consistent with directed acyclic graphs. *Ecology*
101(3), e02960. <https://doi.org/10.1002/ecy.2960>
