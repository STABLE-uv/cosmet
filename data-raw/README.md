# data-raw

Script and tables that build the data sets of *cosmet*. This folder is
excluded from the package tarball (`.Rbuildignore`).

| File | Content |
|---|---|
| `azoxy.R` | Builds `data/azoxy.rda` (the counts in long format, one row per tank, sampling day and taxon) and `data/amador2024_thresholds.rda` (the factors of the transformation and the abundance thresholds of the criteria of Amador et al. 2024, Supplementary Text S11). Run from the package root, in a UTF-8 locale: `Rscript data-raw/azoxy.R` (R package *usethis*, Wickham et al. 2023) |
| `azoxy_exposure.R` | Builds `data/azoxy_exposure.rda` (the measured azoxystrobin concentrations, one row per mesocosm and sampling occasion) from `azoxystrobin/exposure.csv`. Run from the package root: `Rscript data-raw/azoxy_exposure.R` (R package *usethis*) |
| `amador2024_groups.R` | Builds `data/amador2024_groups.rda`: the trophic group of each taxon of `azoxy` in the structural equation model of Amador et al. (2024), recovered from the table of the model (its totals by mesocosm and day). Run from the package root: `Rscript data-raw/amador2024_groups.R` (R package *usethis*) |
| `azoxy_functions.R` | Builds `data/azoxy_functions.rda` (decomposition, periphyton colonisation and macrophyte growth, one row per mesocosm, sampling day and endpoint) from `azoxystrobin/functions.csv`, with the treatment and replicate of `azoxy` and the number of the mesocosm of `azoxy_exposure`. Run from the package root: `Rscript data-raw/azoxy_functions.R` (R package *usethis*) |
| `azoxy_traits.R` | Builds `data/azoxy_traits.rda` (typical individual masses and diet profiles of the taxa of `azoxy`) and `data/azoxy_links.rda` (potential trophic links among them) with the R packages *bmassa* 0.7.0 and *bwebs* 0.8.0 (<https://github.com/STABLE-uv>) and *usethis*. Run from the package root: `Rscript data-raw/azoxy_traits.R` |
| `water_sediment.R` | Simulates `data/water_sediment.rda`, a water-sediment study in the style of OECD Test No. 308 (two systems, parent and metabolite M1, water and sediment, values below the LOD and LOQ marked), from a linear system with known rates, solved exactly. Released under the MIT licence of the package. Run from the package root: `Rscript data-raw/water_sediment.R` (R package *usethis*) |
| `multistress.R` | Simulates `data/multistress.rda`, `data/multistress_traits.rda` and `data/multistress_functions.rda`: a factorial mesocosm experiment of an insecticide and three temperature regimes (six treatments, 24 mesocosms, seven sampling days), with group totals that follow known structural equations on the log scale (stressor effects and interactions, delayed grazing, persistence, random intercepts by mesocosm) and Poisson counts by taxon. Released under the MIT licence of the package. Run from the package root: `Rscript data-raw/multistress.R` (R package *usethis*) |
| `hermann2024.R` | Builds `data/hermann2024.rda` (the phytoplankton, zooplankton and macroinvertebrates in long format, one row per mesocosm, sampling day and taxon), `data/hermann2024_functions.rda` (the proportion of leaf litter lost in fine- and coarse-mesh bags) and `data/hermann2024_traits.rda` (the taxonomic group of each taxon) from the tables of Hermann et al. (2024) as the R package *must* 0.4.0 distributes them (<https://github.com/pabloamadorc/must>, files `data/hermann_*.rda`, MD5 sums checked), which come from the file of the authors on Zenodo (<https://doi.org/10.5281/zenodo.11520459>, CC BY 4.0). Gives the mesocosms of the community tables their numbers (the replicate number is the rank of the number within the treatment) and checks this correspondence against the chlorophyll-a. Run from the package root with the *must* repository in `../must`: `Rscript data-raw/hermann2024.R` (R package *usethis*) |
| `azoxystrobin/` | `design.csv` (habitat, treatment, concentration and replicate of each tank) and the counts of `phytoplankton.csv` (cells/mL), `zooplankton.csv` (individuals/L) and `macroinvertebrates.csv` (individuals per sample: the two traps of a tank on one day), as distributed in `inst/extdata/azoxystrobin/` of the R package *bmassa*; `exposure.csv`, the measured azoxystrobin (µg/L) from the laboratory table of the experiment; and `functions.csv`, the functional endpoints from the table of the structural equation model of the article (one row per mesocosm and day, with the number of the mesocosm). The scripts check their MD5 sums |

The counts, concentrations and functional endpoints come from the mesocosm experiment of Amador P, Vega C, Navarro
Pacheco NI, Moratalla-López J, Palacios J, Crettaz Minaglia MC, López I, Díaz
M, Rico A (2024). Effects of the fungicide azoxystrobin in two habitats
representative of Mediterranean coastal wetlands: a mesocosm experiment.
*Aquatic Toxicology* 267, 106828.
<https://doi.org/10.1016/j.aquatox.2023.106828>. Licence: CC BY 4.0; cite the
article when you use them.

The communities and the leaf litter of `hermann2024` and
`hermann2024_functions` come from Hermann M, Polazzo F, Cherta L,
Crettaz-Minaglia M, García-Astillero A, Peeters ETHM, Rico A, Van den Brink
PJ (2024). Combined stress of an insecticide and heatwaves or elevated
temperature induce community and food web effects in a Mediterranean
freshwater ecosystem. *Water Research* 260, 121903.
<https://doi.org/10.1016/j.watres.2024.121903>; data on Zenodo,
<https://doi.org/10.5281/zenodo.11520459>. Licence: CC BY 4.0; cite the
article and the data when you use them.
