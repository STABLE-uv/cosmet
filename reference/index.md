# Package index

## Data and design

The data of an experiment, the check of its design and the scale of the
analyses.

- [`meso_data()`](https://stable-uv.github.io/cosmet/reference/meso_data.md)
  : Mesocosm experiment data
- [`check_design()`](https://stable-uv.github.io/cosmet/reference/check_design.md)
  : Check the design of a mesocosm experiment
- [`transform_response()`](https://stable-uv.github.io/cosmet/reference/transform_response.md)
  : Transform the values to the scale of the analyses
- [`taxon_eligibility()`](https://stable-uv.github.io/cosmet/reference/taxon_eligibility.md)
  : Taxa that can be evaluated

## Effects on populations

Each treatment against the control for every taxon and sampling date, no
observed effect concentrations and minimum detectable differences.

- [`test_control()`](https://stable-uv.github.io/cosmet/reference/test_control.md)
  : Compare every treatment with the control
- [`derive_noec()`](https://stable-uv.github.io/cosmet/reference/derive_noec.md)
  : No observed effect concentrations
- [`noec_criteria()`](https://stable-uv.github.io/cosmet/reference/noec_criteria.md)
  [`amador2024_criteria()`](https://stable-uv.github.io/cosmet/reference/noec_criteria.md)
  : Criteria for consistent, treatment-related effects
- [`noec_table()`](https://stable-uv.github.io/cosmet/reference/noec_table.md)
  : Tables of NOECs for reports
- [`calc_mdd()`](https://stable-uv.github.io/cosmet/reference/calc_mdd.md)
  : Minimum detectable differences

## Effects on the community

Principal response curves, their tests and the community NOECs.

- [`fit_prc()`](https://stable-uv.github.io/cosmet/reference/fit_prc.md)
  : Principal response curves
- [`test_prc()`](https://stable-uv.github.io/cosmet/reference/test_prc.md)
  : Test the principal response curves
- [`community_noec()`](https://stable-uv.github.io/cosmet/reference/community_noec.md)
  : Community NOECs

## Exposure

Measured concentrations, dissipation after each application,
time-weighted averages and the exposure of a NOEC.

- [`meso_exposure()`](https://stable-uv.github.io/cosmet/reference/meso_exposure.md)
  : Measured exposure in a mesocosm experiment or a water-sediment study
- [`fit_dissipation()`](https://stable-uv.github.io/cosmet/reference/fit_dissipation.md)
  : Dissipation of the test substance after each application
- [`predict(`*`<meso_dissipation>`*`)`](https://stable-uv.github.io/cosmet/reference/predict.meso_dissipation.md)
  : Fitted dissipation curves
- [`calc_twa()`](https://stable-uv.github.io/cosmet/reference/calc_twa.md)
  : Time-weighted average concentrations
- [`compare_nominal()`](https://stable-uv.github.io/cosmet/reference/compare_nominal.md)
  : Measured concentrations against the nominal ones
- [`express_noec()`](https://stable-uv.github.io/cosmet/reference/express_noec.md)
  : A NOEC expressed in different exposure metrics

## Degradation kinetics

The kinetic models of FOCUS, water-sediment studies and ‘mkin’.

- [`fit_kinetics()`](https://stable-uv.github.io/cosmet/reference/fit_kinetics.md)
  : Degradation kinetics of FOCUS
- [`fit_water_sediment()`](https://stable-uv.github.io/cosmet/reference/fit_water_sediment.md)
  : Degradation and transfer in a water-sediment system
- [`predict(`*`<meso_kinetics>`*`)`](https://stable-uv.github.io/cosmet/reference/predict.meso_kinetics.md)
  [`predict(`*`<meso_water_sediment>`*`)`](https://stable-uv.github.io/cosmet/reference/predict.meso_kinetics.md)
  : Curves of a kinetic fit
- [`to_mkin()`](https://stable-uv.github.io/cosmet/reference/to_mkin.md)
  [`from_mkin()`](https://stable-uv.github.io/cosmet/reference/to_mkin.md)
  : Exchange data and fits with mkin

## Groups of taxa

Trophic or functional groups of the taxa and their totals by sample.

- [`rule_community()`](https://stable-uv.github.io/cosmet/reference/group_rules.md)
  [`rule_size()`](https://stable-uv.github.io/cosmet/reference/group_rules.md)
  [`rule_diet()`](https://stable-uv.github.io/cosmet/reference/group_rules.md)
  [`rule_trait()`](https://stable-uv.github.io/cosmet/reference/group_rules.md)
  [`amador2024_rules()`](https://stable-uv.github.io/cosmet/reference/group_rules.md)
  : Rules to assign taxa to groups
- [`assign_groups()`](https://stable-uv.github.io/cosmet/reference/assign_groups.md)
  : Groups of the taxa from rules by community
- [`group_totals()`](https://stable-uv.github.io/cosmet/reference/group_totals.md)
  : Totals of trophic groups by sample
- [`group_links()`](https://stable-uv.github.io/cosmet/reference/group_links.md)
  : Trophic links between groups

## Structural equation models

Direct, indirect and total effects of one or several stressors on groups
of taxa and ecosystem functions.

- [`sem_data()`](https://stable-uv.github.io/cosmet/reference/sem_data.md)
  : Table of a structural equation model
- [`sem_model()`](https://stable-uv.github.io/cosmet/reference/sem_model.md)
  : Paths of a structural equation model
- [`fit_sem()`](https://stable-uv.github.io/cosmet/reference/fit_sem.md)
  : Fit a structural equation model
- [`summary(`*`<meso_sem>`*`)`](https://stable-uv.github.io/cosmet/reference/summary.meso_sem.md)
  : Summary of a structural equation model
- [`prune_sem()`](https://stable-uv.github.io/cosmet/reference/prune_sem.md)
  : Remove paths that are not significant
- [`sem_effects()`](https://stable-uv.github.io/cosmet/reference/sem_effects.md)
  : Direct, indirect and total effects of a structural equation model
- [`sem_scenarios()`](https://stable-uv.github.io/cosmet/reference/sem_scenarios.md)
  : Effects of combinations of stressors
- [`compare_sem()`](https://stable-uv.github.io/cosmet/reference/compare_sem.md)
  : Compare structural equation models
- [`amador2024_paths()`](https://stable-uv.github.io/cosmet/reference/amador2024_paths.md)
  : Paths of the final structural equation model of Amador et al. (2024)

## Plots

- [`plot_exposure()`](https://stable-uv.github.io/cosmet/reference/plot_exposure.md)
  : Plot the measured exposure
- [`plot_kinetics()`](https://stable-uv.github.io/cosmet/reference/plot_kinetics.md)
  : Plot kinetic fits
- [`plot_mass_balance()`](https://stable-uv.github.io/cosmet/reference/plot_mass_balance.md)
  : Plot the mass balance of a water-sediment study
- [`plot_mdd()`](https://stable-uv.github.io/cosmet/reference/plot_mdd.md)
  : Plot the minimum detectable differences
- [`plot_noec()`](https://stable-uv.github.io/cosmet/reference/plot_noec.md)
  : Plot the NOECs of every taxon and time
- [`plot_prc()`](https://stable-uv.github.io/cosmet/reference/plot_prc.md)
  : Plot principal response curves
- [`plot_sem()`](https://stable-uv.github.io/cosmet/reference/plot_sem.md)
  : Path diagram of a structural equation model
- [`plot_timecourse()`](https://stable-uv.github.io/cosmet/reference/plot_timecourse.md)
  : Plot taxa over time

## Data sets

- [`azoxy`](https://stable-uv.github.io/cosmet/reference/azoxy.md) :
  Counts of the azoxystrobin mesocosm experiment
- [`azoxy_exposure`](https://stable-uv.github.io/cosmet/reference/azoxy_exposure.md)
  : Measured azoxystrobin in the mesocosm experiment
- [`azoxy_functions`](https://stable-uv.github.io/cosmet/reference/azoxy_functions.md)
  : Functional endpoints of the azoxystrobin mesocosm experiment
- [`azoxy_traits`](https://stable-uv.github.io/cosmet/reference/azoxy_traits.md)
  : Sizes and diets of the taxa of the azoxystrobin experiment
- [`azoxy_links`](https://stable-uv.github.io/cosmet/reference/azoxy_links.md)
  : Potential trophic links among the taxa of the azoxystrobin
  experiment
- [`amador2024_groups`](https://stable-uv.github.io/cosmet/reference/amador2024_groups.md)
  : Trophic groups of the structural equation model of Amador et al.
  (2024)
- [`amador2024_thresholds`](https://stable-uv.github.io/cosmet/reference/amador2024_thresholds.md)
  : Thresholds of the criteria of Amador et al. (2024)
- [`hermann2024`](https://stable-uv.github.io/cosmet/reference/hermann2024.md)
  [`hermann2024_functions`](https://stable-uv.github.io/cosmet/reference/hermann2024.md)
  [`hermann2024_traits`](https://stable-uv.github.io/cosmet/reference/hermann2024.md)
  : Insecticide and temperature mesocosm experiment of Hermann et al.
  (2024)
- [`multistress`](https://stable-uv.github.io/cosmet/reference/multistress.md)
  [`multistress_traits`](https://stable-uv.github.io/cosmet/reference/multistress.md)
  [`multistress_functions`](https://stable-uv.github.io/cosmet/reference/multistress.md)
  : Simulated multiple-stressor mesocosm experiment
- [`water_sediment`](https://stable-uv.github.io/cosmet/reference/water_sediment.md)
  : A simulated water-sediment study
