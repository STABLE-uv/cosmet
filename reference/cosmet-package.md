# cosmet: Methods in Aquatic Mesocosm Experiments

Analyses the data of aquatic mesocosm and microcosm experiments with
chemicals, from the validation of the design to the effects on
populations and communities. Compares every treatment with the control
for each taxon and sampling date with the step-down test of Williams
(1972) [doi:10.2307/2556164](https://doi.org/10.2307/2556164) or the
test of Dunnett (1955)
[doi:10.1080/01621459.1955.10501294](https://doi.org/10.1080/01621459.1955.10501294)
, derives no observed effect concentrations with optional criteria for
consistent effects, computes minimum detectable differences following
Brock et al. (2015)
[doi:10.1007/s11356-014-3398-2](https://doi.org/10.1007/s11356-014-3398-2)
, and fits and tests principal response curves (van den Brink and ter
Braak 1999
[doi:10.1002/etc.5620180207](https://doi.org/10.1002/etc.5620180207) )
with 'vegan'. For the measured exposure, fits first-order dissipation
after each application, the kinetic models of the FOCUS guidance on
degradation kinetics for parent compounds and metabolites, and the
two-compartment model of water-sediment studies; computes time-weighted
average concentrations, expresses effect concentrations in each exposure
metric, and exchanges data and fits with 'mkin'. Structural equation
models of groups of taxa, defined by size, diet or traits, give the
direct and indirect effects of one or several stressors and of their
interactions with 'lavaan' or 'piecewiseSEM', with delays between groups
and comparisons between groups of samples; counts, densities and
proportions can be fitted with their own distributions with 'glmmTMB',
and the effects of combinations of stressors are then simulated with the
parametric g-formula (Robins 1986
[doi:10.1016/0270-0255(86)90088-6](https://doi.org/10.1016/0270-0255%2886%2990088-6)
). Includes the counts, the functional endpoints and the measured
concentrations of the azoxystrobin mesocosm experiment of Amador et al.
(2024)
[doi:10.1016/j.aquatox.2023.106828](https://doi.org/10.1016/j.aquatox.2023.106828)
, the communities and leaf litter decomposition of the insecticide and
temperature experiment of Hermann et al. (2024)
[doi:10.1016/j.watres.2024.121903](https://doi.org/10.1016/j.watres.2024.121903)
, a simulated multiple-stressor experiment and a simulated
water-sediment study.

## Options

- `cosmet.palette`: colour map of the plots, the default of `palette` in
  [`plot_prc()`](https://stable-uv.github.io/cosmet/reference/plot_prc.md),
  [`plot_timecourse()`](https://stable-uv.github.io/cosmet/reference/plot_timecourse.md),
  [`plot_exposure()`](https://stable-uv.github.io/cosmet/reference/plot_exposure.md),
  [`plot_noec()`](https://stable-uv.github.io/cosmet/reference/plot_noec.md),
  [`plot_mdd()`](https://stable-uv.github.io/cosmet/reference/plot_mdd.md),
  [`plot_kinetics()`](https://stable-uv.github.io/cosmet/reference/plot_kinetics.md)
  and
  [`plot_mass_balance()`](https://stable-uv.github.io/cosmet/reference/plot_mass_balance.md)
  (`"viridis"` if it is not set). For example,
  `options(cosmet.palette = "cividis")` changes it for the session.

## See also

Useful links:

- <https://stable-uv.github.io/cosmet/>

- <https://github.com/STABLE-uv/cosmet>

- Report bugs at <https://github.com/STABLE-uv/cosmet/issues>

## Author

**Maintainer**: Pablo Amador Crespo <pamadorc@gmail.com>
([ORCID](https://orcid.org/0000-0002-3793-8794)) \[copyright holder\]

Authors:

- Andreu Rico ([ORCID](https://orcid.org/0000-0002-1820-4218))
