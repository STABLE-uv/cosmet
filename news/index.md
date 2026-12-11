# Changelog

## cosmet 0.1.0.9000

### Breaking changes

- `s11_criteria()` and `s11_thresholds` are now
  [`amador2024_criteria()`](https://stable-uv.github.io/cosmet/reference/noec_criteria.md)
  and `amador2024_thresholds`, named after the study that defined the
  criteria rather than the supplementary text that describes them. The
  old names are no longer available.

### New features

- Structural equation models (SEM) and path analysis of the effects on
  the community, as in Amador et al. (2024), for any design:
  - [`assign_groups()`](https://stable-uv.github.io/cosmet/reference/assign_groups.md)
    puts the taxa in groups with one rule per community: the whole
    community
    ([`rule_community()`](https://stable-uv.github.io/cosmet/reference/group_rules.md)),
    size classes
    ([`rule_size()`](https://stable-uv.github.io/cosmet/reference/group_rules.md),
    for example the individual masses of ‘bmassa’), the main type of the
    diet
    ([`rule_diet()`](https://stable-uv.github.io/cosmet/reference/group_rules.md),
    for example the diet profiles of ‘bwebs’) or a column of traits
    ([`rule_trait()`](https://stable-uv.github.io/cosmet/reference/group_rules.md),
    for example functional feeding groups), with groups given by hand;
    [`amador2024_rules()`](https://stable-uv.github.io/cosmet/reference/group_rules.md)
    gives the trophic groups of the article (phytoplankton, micro- and
    macrozooplankton, herbivores, detritivores and predators);
  - [`group_totals()`](https://stable-uv.github.io/cosmet/reference/group_totals.md)
    adds up the abundance or the biomass of each group by sample, from
    one or several communities;
  - [`group_links()`](https://stable-uv.github.io/cosmet/reference/group_links.md)
    summarises a food web among taxa (such as the metaweb of ‘bwebs’) as
    links between groups;
  - [`sem_data()`](https://stable-uv.github.io/cosmet/reference/sem_data.md)
    builds the table of the model: group totals, other measured
    variables (such as functional endpoints), the stressors (the nominal
    concentration, or several stressors by treatment, mesocosm, sample
    or time, numeric or categorical, as in factorial designs) and
    covariates, with the transformation ln(A x + 1); `interactions` adds
    products of stressors (no default with two or more), `lags` the
    values of earlier samples and `by` a grouping for multigroup fits;
  - [`sem_model()`](https://stable-uv.github.io/cosmet/reference/sem_model.md)
    writes the paths: the saturated model of the article, a model whose
    paths among groups follow the trophic links (top-down or bottom-up,
    at the same time or with a delay, with autoregressive paths), with
    the direct effects of all the stressors or of those of the
    hypothesis (`direct`), or any paths; it checks that the regressions
    are acyclic and gives the degrees of freedom;
  - [`fit_sem()`](https://stable-uv.github.io/cosmet/reference/fit_sem.md)
    fits the model with ‘lavaan’ (maximum likelihood, the indices of fit
    of the article, standard errors robust to the repeated samples of a
    mesocosm with `repeated = "cluster"`) or ‘piecewiseSEM’ (one
    regression per response, random intercepts by mesocosm with
    `repeated = "random"`, tests of directed separation);
    [`summary()`](https://rdrr.io/r/base/summary.html) gives the tables.
    With `group`, it fits the model to each group (for example habitats
    or periods) and tests the equality of each regression between groups
    (and, with lavaan, of all of them);
  - [`prune_sem()`](https://stable-uv.github.io/cosmet/reference/prune_sem.md)
    removes the regressions that are not significant, one at a time,
    from a saturated model;
  - [`sem_effects()`](https://stable-uv.github.io/cosmet/reference/sem_effects.md)
    gives the direct effects, the effect along each indirect path and
    the total indirect and total effects, unstandardized and
    standardized, with Monte Carlo confidence intervals;
  - [`sem_scenarios()`](https://stable-uv.github.io/cosmet/reference/sem_scenarios.md)
    gives the effect of each combination of stressors (for example
    insecticide and heatwave against the control), split into direct and
    indirect effects and into the part of the stressors and that of
    their interaction, and conditional effects of one stressor at a
    level of another;
  - [`compare_sem()`](https://stable-uv.github.io/cosmet/reference/compare_sem.md)
    sets the fit, AIC and Akaike weights of several models of the same
    data side by side (for example top-down against bottom-up);
  - [`plot_sem()`](https://stable-uv.github.io/cosmet/reference/plot_sem.md)
    draws the path diagram, in the style of Figure 7 of the article
    (needs ‘ggplot2’);
  - [`amador2024_paths()`](https://stable-uv.github.io/cosmet/reference/amador2024_paths.md)
    gives the paths of the final model of the article; with the data of
    the package it gives its fit (chi-squared 27.44, 19 degrees of
    freedom) and its standardized coefficients;
  - responses that are not normal: with `family`,
    [`fit_sem()`](https://stable-uv.github.io/cosmet/reference/fit_sem.md)
    fits counts (`"poisson"`, `"negative_binomial"`), positive densities
    (`"gamma"`), proportions (`"beta"`) and presence and absence
    (`"binomial"`) as generalized linear (mixed) models with ‘glmmTMB’
    inside ‘piecewiseSEM’, tests the independence claims in both
    directions when the links are not linear (keeping the smaller
    p-value) and standardizes their coefficients on the scale of the
    link (observed-empirical or latent-theoretical, as ‘piecewiseSEM’);
    [`sem_scenarios()`](https://stable-uv.github.io/cosmet/reference/sem_scenarios.md)
    then simulates the direct, indirect and total effects of each
    combination of stressors (the parametric g-formula, with the natural
    direct effect), as differences and ratios of expected values,
    averaging over mesocosms or for a mesocosm with an average random
    intercept (`random`, no default with random intercepts);
    [`sem_effects()`](https://stable-uv.github.io/cosmet/reference/sem_effects.md)
    gives effects on the scale of the link only along paths through
    Gaussian responses. ‘lavaan’, ‘piecewiseSEM’ (2.3.0 or later),
    ‘glmmTMB’ and ‘nlme’ are suggested packages. New vignettes:
    [`vignette("sem")`](https://stable-uv.github.io/cosmet/articles/sem.md),
    [`vignette("sem-designs")`](https://stable-uv.github.io/cosmet/articles/sem-designs.md)
    and
    [`vignette("sem-glmm")`](https://stable-uv.github.io/cosmet/articles/sem-glmm.md).
- New data: `amador2024_groups` (the trophic groups of the model of
  Amador et al. 2024, recovered from the table of the model),
  `azoxy_functions` (decomposition, periphyton colonisation and
  macrophyte growth of the azoxystrobin experiment, CC BY 4.0),
  `azoxy_traits` (masses from ‘bmassa’ 0.7.0 and diets from ‘bwebs’
  0.8.0 of the taxa of `azoxy`) and `azoxy_links` (the potential trophic
  links among them from ‘bwebs’), and `multistress`,
  `multistress_traits` and `multistress_functions`, a simulated
  factorial experiment of an insecticide and three temperature regimes
  with known effects (MIT), and `hermann2024`, `hermann2024_functions`
  and `hermann2024_traits`, the phytoplankton, zooplankton,
  macroinvertebrates and leaf litter decomposition of the imidacloprid
  and temperature experiment of Hermann et al. (2024), with the
  taxonomic group of each taxon (CC BY 4.0).
- `azoxy_functions` gives the number of each mesocosm (as in
  `azoxy_exposure`) and its treatment and replicate (as in `azoxy`), so
  that the measured exposure can be joined to the counts.
- Measured exposure.
  [`meso_exposure()`](https://stable-uv.github.io/cosmet/reference/meso_exposure.md)
  validates the concentrations measured in each mesocosm and assigns
  every sample to the application it follows; samples taken on the day
  of an application are marked as taken before or after it
  (`timing_col`). It takes a single application, several applications at
  the same times in all the treatments, or a schedule for each treatment
  with the nominal concentration of each application (`applications` as
  a data frame).
- [`fit_dissipation()`](https://stable-uv.github.io/cosmet/reference/fit_dissipation.md)
  fits first-order dissipation after each application, by default as a
  regression of ln C on the time since the application with one rate
  constant per application, and gives the rate constants with their
  confidence intervals, the DT50 and the DT90. `method = "nonlinear"`
  fits the untransformed concentrations (the recommendation of FOCUS
  2014), `k_by = "series"` one rate constant for all the applications
  and `by = "mesocosm"` one fit per mesocosm.
  [`predict()`](https://rdrr.io/r/stats/predict.html) gives the fitted
  curves.
- [`calc_twa()`](https://stable-uv.github.io/cosmet/reference/calc_twa.md)
  computes time-weighted average concentrations over windows that start
  at the first application of each treatment, from the measured
  concentrations (trapezoidal rule) or from the fitted curves, also as a
  percentage of the nominal concentration (`twa_pct_nominal`).
- [`compare_nominal()`](https://stable-uv.github.io/cosmet/reference/compare_nominal.md)
  compares the concentration measured right after each application with
  its nominal concentration (`pct_nominal`) and, with the sample taken
  right before it, the increase it produced (`pct_added`).
  [`fit_dissipation()`](https://stable-uv.github.io/cosmet/reference/fit_dissipation.md)
  gives the fitted initial concentrations as a percentage of the nominal
  one (`c0_pct_nominal`).
- [`plot_exposure()`](https://stable-uv.github.io/cosmet/reference/plot_exposure.md)
  draws the measured concentrations over time, one panel per treatment,
  with its applications, its nominal concentration and the fitted curves
  (needs ‘ggplot2’).
- `azoxy_exposure`: measured azoxystrobin of the experiment of Amador et
  al. (2024).
- The plots take `palette`, a colour map of ‘viridisLite’ (`"viridis"`,
  `"magma"`, `"inferno"`, `"plasma"`, `"cividis"`, `"rocket"` or
  `"mako"`), whose default is the option `cosmet.palette`. All of them
  now use `"viridis"` by default, the grids of
  [`plot_noec()`](https://stable-uv.github.io/cosmet/reference/plot_noec.md)
  and
  [`plot_mdd()`](https://stable-uv.github.io/cosmet/reference/plot_mdd.md)
  too (before, `"mako"`).
- Water-sediment studies and metabolites.
  [`meso_exposure()`](https://stable-uv.github.io/cosmet/reference/meso_exposure.md)
  takes several compartments (`compartment_col`, for example water and
  sediment) and substances (`substance_col`, with the applied one in
  `parent`), a unit for each compartment, studies without a control
  (`control = NULL`, `treatment_col = NULL`) and replicates without an
  identity (`mesocosm_col = NULL`, for destructive sampling). Values
  below the limit of detection or of quantification are marked
  (`limit_col`, `lod_col`, `loq_col`) and treated as `below_limit` says,
  which has no default: the rules of FOCUS (2014), half the limit, the
  limit, zero, left out, or censored.
- [`fit_kinetics()`](https://stable-uv.github.io/cosmet/reference/fit_kinetics.md)
  fits the kinetic models of FOCUS (2014) to the parent (SFO, FOMC, DFOP
  and HS) and to the parent and one metabolite (SFO-SFO, `metabolite`):
  DT50 and DT90 with their intervals, the DT50 for modelling, the
  chi-square error and the t-test of the rate constants, and the
  formation fraction, DT50 and largest amount of the metabolite.
  Censored values enter a Tobit likelihood. Several compartments are
  added up (the whole system of a water-sediment study).
- [`fit_water_sediment()`](https://stable-uv.github.io/cosmet/reference/fit_water_sediment.md)
  fits the two-compartment model of FOCUS Level P-II: the degradation
  half-lives (DegT50) in the water and in the sediment, the DT50 and
  DT90 of the whole system and of the disappearance from the water, and
  the largest amount in the sediment.
- [`to_mkin()`](https://stable-uv.github.io/cosmet/reference/to_mkin.md)
  and
  [`from_mkin()`](https://stable-uv.github.io/cosmet/reference/to_mkin.md)
  exchange data and fits with ‘mkin’ (now among the suggested packages),
  for models with several metabolites and compartments.
- [`express_noec()`](https://stable-uv.github.io/cosmet/reference/express_noec.md)
  expresses NOECs (of
  [`derive_noec()`](https://stable-uv.github.io/cosmet/reference/derive_noec.md),
  or nominal concentrations) as the nominal, the initial and the maximum
  measured concentration and time-weighted averages over several
  windows.
- [`calc_twa()`](https://stable-uv.github.io/cosmet/reference/calc_twa.md),
  [`compare_nominal()`](https://stable-uv.github.io/cosmet/reference/compare_nominal.md),
  [`fit_dissipation()`](https://stable-uv.github.io/cosmet/reference/fit_dissipation.md)
  and
  [`plot_exposure()`](https://stable-uv.github.io/cosmet/reference/plot_exposure.md)
  take `substance` and `compartment`; `calc_twa(method = "model")` also
  takes the fits of
  [`fit_kinetics()`](https://stable-uv.github.io/cosmet/reference/fit_kinetics.md).
- [`plot_kinetics()`](https://stable-uv.github.io/cosmet/reference/plot_kinetics.md)
  draws kinetic fits with their data, or their residuals;
  [`plot_mass_balance()`](https://stable-uv.github.io/cosmet/reference/plot_mass_balance.md),
  the amounts of each substance in each compartment and their sum, in
  percent of the applied amount.
- `water_sediment`: a simulated water-sediment study with a metabolite
  and values below the limits.
- New vignette,
  [`vignette("exposure")`](https://stable-uv.github.io/cosmet/articles/exposure.md):
  from a water-sediment study to the exposure of a mesocosm.
- Criterion b takes one abundance threshold per taxon:
  `noec_criteria(min_abundance =)` accepts a vector named by the taxon,
  and
  [`amador2024_criteria()`](https://stable-uv.github.io/cosmet/reference/noec_criteria.md)
  the community of each taxon. Data that mix communities with different
  thresholds in Amador et al. (2024), such as rotifers (10
  individuals/L) and cladocerans and copepods (3 individuals/L), or
  small and large phytoplankton, are analysed in a single call.

### Documentation

- New title: “Methods in Aquatic Mesocosm Experiments” (before,
  “Analysis of Ecotoxicological Mesocosm Experiments”).
- The package has a logo and a website,
  <https://stable-uv.github.io/cosmet/>, with the help pages grouped by
  step, the vignettes and this list of changes. GitHub Actions rebuilds
  it after every change to the main branch of the public repository.
- [`vignette("cosmet")`](https://stable-uv.github.io/cosmet/articles/cosmet.md)
  follows the experiment: first the measured exposure, then the effects
  on the populations, whose NOECs are also given as measured
  concentrations and time-weighted averages
  ([`express_noec()`](https://stable-uv.github.io/cosmet/reference/express_noec.md)),
  and last the effects on the community. The example of treatments with
  their own schedule of applications is now in
  [`vignette("exposure")`](https://stable-uv.github.io/cosmet/articles/exposure.md).

### Bug fixes

- [`plot_prc()`](https://stable-uv.github.io/cosmet/reference/plot_prc.md):
  the names of the taxa in the panel of weights no longer overlap when
  their weights are close, and the longest ones are no longer cut on the
  right. They are moved up or down with ‘ggrepel’ (now among the
  suggested packages), each with a line to its weight, in a column as
  wide as the longest name, measured when the plot is drawn with the
  fonts of the device and the font of the names; a theme added to the
  plot (for example `& theme_bw()`) no longer takes that room away, and
  names in a font wider than the default of the device (for example one
  set with
  [`ggplot2::update_geom_defaults()`](https://ggplot2.tidyverse.org/reference/update_defaults.html)
  for ‘ggrepel’) are not cut either and all start at the edge of the
  panel.
- [`plot_noec()`](https://stable-uv.github.io/cosmet/reference/plot_noec.md)
  and
  [`plot_mdd()`](https://stable-uv.github.io/cosmet/reference/plot_mdd.md)
  draw the legend key of every class, also of those absent from the
  data, whose keys were left blank with ‘ggplot2’ 3.5.0 or later.

### Changes with respect to the original scripts

- The article describes the dissipation rate constants as a regression
  of the ln-transformed concentrations, but the original script averaged
  the negative rates ln(C2 / C1) / (t2 - t1) between consecutive
  sampling days, over both applications.
  [`fit_dissipation()`](https://stable-uv.github.io/cosmet/reference/fit_dissipation.md)
  fits the regression, one rate constant per application. In the
  azoxystrobin data the dissipation slowed down after the second
  application, most of all in the water spring (DT50 of 17 to 29 days
  after the first application and 40 to 43 days after the second,
  against 21 to 31 days from the original script).
- The original script placed the sample taken before the second
  application on day 13, with a one-day ramp up to the sample taken
  after it on day 14.
  [`calc_twa()`](https://stable-uv.github.io/cosmet/reference/calc_twa.md)
  keeps both on day 14, where the profile jumps. The 7-day time-weighted
  averages are identical; those of 14 to 56 days are 0.4 % to 3.0 %
  lower.

## cosmet 0.1.0

First version.

### New features

- [`meso_data()`](https://stable-uv.github.io/cosmet/reference/meso_data.md)
  validates a long table of a mesocosm experiment (mesocosm, time,
  treatment, concentration, taxon, value) and keeps observed zeros,
  unknown values and samples not taken apart. `zero_fill` (no default)
  says whether a taxon without a row in an analysed sample is a zero.
  [`check_design()`](https://stable-uv.github.io/cosmet/reference/check_design.md)
  reports replication and missing samples.
- [`transform_response()`](https://stable-uv.github.io/cosmet/reference/transform_response.md)
  sets the scale of the analyses, ln(A x + 1), and keeps the original
  values.
- [`taxon_eligibility()`](https://stable-uv.github.io/cosmet/reference/taxon_eligibility.md)
  summarises abundance and frequency in the controls.
- [`test_control()`](https://stable-uv.github.io/cosmet/reference/test_control.md)
  compares every treatment with the control by taxon and time with the
  step-down Williams test (simulated null distribution;
  `step_variance = "all"`, the procedure of Williams 1971 and 1972, or
  `"reduced"`, that of the original analysis script of the authors) or
  with Dunnett’s test (adjusted p-values and simultaneous intervals by
  numerical integration, without randomness).
- [`derive_noec()`](https://stable-uv.github.io/cosmet/reference/derive_noec.md)
  gives NOECs and LOECs with optional criteria for consistent effects
  ([`noec_criteria()`](https://stable-uv.github.io/cosmet/reference/noec_criteria.md),
  and `s11_criteria()` with the thresholds of Text S11 of Amador et
  al. 2024, converted between compatible units);
  [`noec_table()`](https://stable-uv.github.io/cosmet/reference/noec_table.md)
  lays them out for reports.
- [`calc_mdd()`](https://stable-uv.github.io/cosmet/reference/calc_mdd.md)
  computes minimum detectable differences following Brock et al. (2015),
  with their classes, next to the estimated effect and its interval.
- [`fit_prc()`](https://stable-uv.github.io/cosmet/reference/fit_prc.md),
  [`test_prc()`](https://stable-uv.github.io/cosmet/reference/test_prc.md)
  and
  [`community_noec()`](https://stable-uv.github.io/cosmet/reference/community_noec.md)
  fit and test principal response curves and derive community NOECs from
  the first principal component of each time.
- [`plot_prc()`](https://stable-uv.github.io/cosmet/reference/plot_prc.md),
  [`plot_noec()`](https://stable-uv.github.io/cosmet/reference/plot_noec.md),
  [`plot_mdd()`](https://stable-uv.github.io/cosmet/reference/plot_mdd.md)
  and
  [`plot_timecourse()`](https://stable-uv.github.io/cosmet/reference/plot_timecourse.md)
  (need ‘ggplot2’;
  [`plot_prc()`](https://stable-uv.github.io/cosmet/reference/plot_prc.md)
  also ‘patchwork’).
- `azoxy`: counts of the azoxystrobin mesocosm experiment of Amador et
  al. (2024), and `s11_thresholds`.

### Changes with respect to the original scripts

- Williams’ test uses by default the variance and isotonic means of all
  groups (`step_variance = "all"`); the original script re-analysed the
  reduced design at each step, which `step_variance = "reduced"`
  reproduces (identical NOECs, LOECs and criteria on the simulated data
  of the script and on the azoxystrobin macroinvertebrates). In the
  `azoxy` data, 49 of 656 NOECs differ between the two
  (`dev/validation/williams_variants.md` in the source).
- The null distribution of Williams’ statistic is simulated with the
  seed for every replication pattern, so the result of a taxon no longer
  depends on the other taxa analysed; p-values differ from the original
  script within Monte Carlo error when more than one pattern is
  simulated.
- Unknown values (`NA`) are no longer left out silently (NOECs) or
  turned into zeros (PRC): see `na_rm` and `zero_fill`.
- The PRC uses an explicit scaling of the taxon weights (`"symmetric"`),
  which does not change with the default of
  [`vegan::summary.prc()`](https://vegandevs.github.io/vegan/reference/prc.html).
- The PRC needs ‘vegan’ 2.6-6 or later (and so R 4.1.0 or later). Since
  that version, ‘vegan’ scales the PRC coefficients so that the product
  of weight and coefficient is the difference from the control fitted by
  the first axis, as van den Brink and ter Braak (1999) define it. The
  original script ran with ‘vegan’ 2.6-4, which gave coefficients
  smaller by a constant factor (0.30 for the macroinvertebrates of the
  eutrophic lake); the taxon weights, the variance explained and the
  permutation tests do not change.
