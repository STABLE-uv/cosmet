#' Counts of the azoxystrobin mesocosm experiment
#'
#' Abundances of phytoplankton, zooplankton and macroinvertebrates in the 24
#' outdoor mesocosms (1230 L) of Amador et al. (2024), with the communities of
#' two habitats of the Albufera Natural Park (Valencia, Spain), a eutrophic
#' lake and a water spring, exposed to the fungicide azoxystrobin: controls
#' and 2, 20 and 200 µg/L, applied twice, on days 0 and 14, three mesocosms
#' each. Samples were taken 7 days before the first application and 7, 21, 35
#' and 56 days after it. Each habitat is a separate experiment.
#'
#' @format A data frame with 12960 rows (one per community, mesocosm, day and
#'   taxon) and 8 columns:
#' \describe{
#'   \item{habitat}{`"eutrophic_lake"` or `"water_spring"` (character).}
#'   \item{tank}{Mesocosm identifier: habitat code (`W` lake, `S` spring),
#'     concentration and replicate (character).}
#'   \item{concentration}{Nominal concentration of azoxystrobin (µg/L).}
#'   \item{day}{Day relative to the first application.}
#'   \item{community}{`"phytoplankton"`, `"zooplankton"` or
#'     `"macroinvertebrates"`.}
#'   \item{taxon}{Taxon as recorded in the data workbook, with its spelling
#'     (character).}
#'   \item{abundance}{Abundance in `unit`. A zero is a taxon looked for and
#'     not found; there are no unknown values.}
#'   \item{unit}{`"cells/mL"` (phytoplankton), `"individuals/L"`
#'     (zooplankton) or `"individuals/sample"` (macroinvertebrates: the
#'     individuals caught in the two traps, 30 x 10 cm each, of a mesocosm
#'     and date).}
#' }
#' @source The data workbook of the authors, as distributed in
#'   `inst/extdata/azoxystrobin` of the R package 'bmassa'; see
#'   `data-raw/azoxy.R` in the source of 'cosmet'. Licence CC BY 4.0: cite
#'   the article when you use them.
#' @references
#' Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
#' Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
#' fungicide azoxystrobin in two habitats representative of Mediterranean
#' coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267, 106828.
#' \doi{10.1016/j.aquatox.2023.106828}
#' @examples
#' table(azoxy$community, azoxy$habitat)
#' head(azoxy[azoxy$abundance > 0, ])
"azoxy"

#' Thresholds of the criteria of Amador et al. (2024)
#'
#' Abundance thresholds of criterion b, by community, of the criteria of
#' Amador et al. (2024) for consistent, treatment-related population effects
#' (described in their Supplementary Text S11), with the factor A of
#' ln(A x + 1) that the study used for each community.
#' [amador2024_criteria()] reads this table.
#'
#' @format A data frame with 5 rows and 4 columns:
#' \describe{
#'   \item{community}{`"phytoplankton_large"`, `"phytoplankton_small"`,
#'     `"microzooplankton"`, `"macrozooplankton"` or
#'     `"macroinvertebrates"`.}
#'   \item{A}{Factor of ln(A x + 1): 33.3 for phytoplankton, 10 for
#'     zooplankton and 2 for macroinvertebrates (Methods of the article).}
#'   \item{min_abundance}{Minimum mean abundance of criterion b.}
#'   \item{unit}{Unit of `min_abundance`.}
#' }
#' @source Supplementary Text S11 and Methods of Amador et al. (2024); see
#'   `data-raw/azoxy.R`.
#' @references
#' Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
#' Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
#' fungicide azoxystrobin in two habitats representative of Mediterranean
#' coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267, 106828.
#' \doi{10.1016/j.aquatox.2023.106828}
#' @examples
#' amador2024_thresholds
"amador2024_thresholds"

#' Trophic groups of the structural equation model of Amador et al. (2024)
#'
#' The trophic group of each taxon of [azoxy] in the structural equation model
#' of Amador et al. (2024): phytoplankton, microzooplankton,
#' macrozooplankton, herbivorous macroinvertebrates, detritivores and
#' predators. The article does not list the taxa of each group; they were
#' recovered from the table of its model, whose totals by mesocosm and day
#' they reproduce (exactly for the macroinvertebrates, within the rounding of
#' the counts of [azoxy] for the plankton).
#'
#' @format A data frame with 108 rows (one per community and taxon of [azoxy])
#'   and 3 columns:
#' \describe{
#'   \item{community}{`"macroinvertebrates"`, `"phytoplankton"` or
#'     `"zooplankton"`.}
#'   \item{taxon}{Name of the taxon, as in [azoxy].}
#'   \item{group}{`"phytoplankton"` (every taxon of the phytoplankton counts,
#'     the ciliates included), `"microzooplankton"` (rotifers, copepod nauplii,
#'     *Hydra* and *Vorticella*), `"macrozooplankton"` (cladocerans, copepods
#'     and ostracods), `"herbivores"`, `"detritivores"` (*Dugastella
#'     valentina* and *Echinogammarus*) or `"predators"` (dragonflies,
#'     damselflies, water beetles and their larvae, *Notonecta* and Gerridae).
#'     The herbivores are the other macroinvertebrates, including taxa that
#'     feed mostly on animals or detritus (*Dugesia*, Hirudinea, Hydracarina,
#'     *Hydroglyphus geminus*, Lumbriculidae).}
#' }
#' @source The table of the structural equation model of the article; see
#'   `data-raw/amador2024_groups.R` in the source of 'cosmet'.
#' @references
#' Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
#' Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
#' fungicide azoxystrobin in two habitats representative of Mediterranean
#' coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267, 106828.
#' \doi{10.1016/j.aquatox.2023.106828}
#' @seealso [assign_groups()], [group_totals()], [amador2024_paths()].
#' @examples
#' table(amador2024_groups$community, amador2024_groups$group)
"amador2024_groups"

#' Functional endpoints of the azoxystrobin mesocosm experiment
#'
#' Organic matter decomposition, periphyton colonisation and macrophyte growth
#' in the 24 mesocosms of [azoxy] (Amador et al. 2024), on the sampling days of
#' the communities, as in the structural equation model of the article. Leaf
#' bags (5 g of dry *Populus* leaves), polypropylene strips and pots with
#' three shoots of *Myriophyllum spicatum* and *Ceratophyllum demersum* were
#' collected or measured every two weeks.
#'
#' @format A data frame with 360 rows (one per mesocosm, day and endpoint) and
#'   8 columns:
#' \describe{
#'   \item{habitat}{`"eutrophic_lake"` or `"water_spring"`.}
#'   \item{tank}{Treatment and replicate of the mesocosm, as in [azoxy]
#'     (`"W-0-1"` etc.).}
#'   \item{mesocosm}{Number of the mesocosm in the experimental site, as in
#'     [azoxy_exposure] (`"M01"` to `"M24"`). The replicates of a habitat and
#'     concentration in [azoxy] are the mesocosms in increasing order of their
#'     number.}
#'   \item{concentration}{Nominal concentration of azoxystrobin (µg/L).}
#'   \item{day}{Sampling day of the communities relative to the first
#'     application (-7, 7, 21, 35 and 56).}
#'   \item{endpoint}{`"decomposition"` (rate of loss of dry mass of the leaves,
#'     g/day), `"periphyton"` (colonisation rate of the strips, mg/day) or
#'     `"macrophytes"` (vertical growth, cm/day: the sum of the mean growth of
#'     the shoots of the two species).}
#'   \item{value}{Value of the endpoint; `NA` for the growth of the macrophytes
#'     on day -7, which was not measured before the first application.}
#'   \item{unit}{Unit of `value`.}
#' }
#' @source The table of the structural equation model of the article; see
#'   `data-raw/azoxy_functions.R` in the source of 'cosmet'. Licence CC BY 4.0:
#'   cite the article when you use them.
#' @references
#' Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
#' Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
#' fungicide azoxystrobin in two habitats representative of Mediterranean
#' coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267, 106828.
#' \doi{10.1016/j.aquatox.2023.106828}
#' @seealso [sem_data()].
#' @examples
#' head(azoxy_functions)
#' aggregate(value ~ endpoint + habitat, data = azoxy_functions, FUN = mean)
"azoxy_functions"

#' Sizes and diets of the taxa of the azoxystrobin experiment
#'
#' The typical mass of an individual of each taxon of [azoxy], from the R
#' package 'bmassa', and its diet, from the R package 'bwebs', to classify the
#' taxa into trophic groups ([assign_groups()]) and compute biomasses
#' ([group_totals()]).
#'
#' @format A data frame with 108 rows (one per community and taxon of [azoxy])
#'   and 14 columns:
#' \describe{
#'   \item{community, taxon}{As in [azoxy].}
#'   \item{mass}{Typical wet mass of an individual (a cell for the
#'     phytoplankton), in mg: the median of 'bmassa' for a population of the
#'     taxon without measured lengths. `NA` for *Vorticella*, "Coccal colony"
#'     and *Pleurogyra*, which 'bmassa' cannot estimate.}
#'   \item{mass_lower, mass_upper}{95 % prediction interval of `mass`.}
#'   \item{mass_level}{Level of the reference data of 'bmassa' from which the
#'     mass is predicted (`"species"`, `"genus"`, `"family"`, `"order"`,
#'     `"class"`).}
#'   \item{animal, producer, macrophyte, microbe, detritus}{Share of each type
#'     of resource in the diet of the consumers (they add up to 1): the diet
#'     profile of 'bwebs', from the studies of its registries that record the
#'     taxon or, failing that, its relatives. `NA` for the producers and for
#'     *Hydra* and *Vorticella*, without records.}
#'   \item{diet_category}{Category of the profile in 'bwebs': `"carnivore"`,
#'     `"herbivore"`, `"detritivore"` (two thirds of the diet or more),
#'     `"omnivore"` or `"herbivore-detritivore"`.}
#'   \item{diet_level}{Taxon level of the profile (`"exact"`, `"genus"` to
#'     `"class"`).}
#'   \item{diet_studies}{Number of studies behind the profile.}
#' }
#' @details The masses do not depend on the habitat or the date: they are the
#'   typical masses of the taxa, without measurements from the experiment.
#'   The diets are those recorded for the taxa in other ecosystems; a few
#'   are doubtful for these mesocosms (for example a diet of plants for
#'   *Dugesia*), and [assign_groups()] can correct them with `manual`.
#' @source `data-raw/azoxy_traits.R` in the source of 'cosmet': 'bmassa'
#'   0.7.0 with its classification of the taxa of this experiment and 'bwebs'
#'   0.8.0 with the registries of Gray et al. (2015) and GATEWAy (Brose et
#'   al. 2019), both by Amador Crespo and Rico (<https://github.com/STABLE-uv>).
#' @references
#' Gray C, Figueroa DH, Hudson LN, Ma A, Perkins D, Woodward G (2015). Joining
#' the dots: an automated method for constructing food webs from compendia of
#' published interactions. *Food Webs* 5, 11–20.
#' \doi{10.1016/j.fooweb.2015.09.001}
#'
#' Brose U et al. (2019). Predator traits determine food-web architecture
#' across ecosystems. *Nature Ecology & Evolution* 3, 919–927.
#' \doi{10.1038/s41559-019-0899-x}
#' @seealso [assign_groups()], [group_totals()], [azoxy_links].
#' @examples
#' head(azoxy_traits[azoxy_traits$community == "zooplankton",
#'                   c("taxon", "mass", "mass_level")])
"azoxy_traits"

#' Potential trophic links among the taxa of the azoxystrobin experiment
#'
#' The links of the metaweb that the R package 'bwebs' infers for the taxa of
#' [azoxy] from published interactions: who could eat whom, not links
#' observed in the mesocosms. [group_links()] summarises them as links between
#' trophic groups.
#'
#' @format A data frame with one row per link (resource eaten by consumer)
#'   and 6 columns:
#' \describe{
#'   \item{resource_community, resource}{Community and taxon eaten.}
#'   \item{consumer_community, consumer}{Community and taxon that eats it.}
#'   \item{evidence}{Taxonomic level of the best record behind the link:
#'     `"exact"` (a record of the taxa themselves), then `"genus"`,
#'     `"family"`, `"order"` or `"class"` (records of relatives).}
#'   \item{n_sources}{Number of studies with records behind the link.}
#' }
#' @details Links to detritus and cannibalism are not included.
#' @source `data-raw/azoxy_traits.R` in the source of 'cosmet': 'bwebs' 0.8.0
#'   with its default matching rule and the registries of Gray et al. (2015)
#'   and GATEWAy (Brose et al. 2019).
#' @references
#' Gray C, Figueroa DH, Hudson LN, Ma A, Perkins D, Woodward G (2015). Joining
#' the dots: an automated method for constructing food webs from compendia of
#' published interactions. *Food Webs* 5, 11–20.
#' \doi{10.1016/j.fooweb.2015.09.001}
#'
#' Brose U et al. (2019). Predator traits determine food-web architecture
#' across ecosystems. *Nature Ecology & Evolution* 3, 919–927.
#' \doi{10.1038/s41559-019-0899-x}
#' @seealso [group_links()], [azoxy_traits].
#' @examples
#' head(azoxy_links)
#' table(azoxy_links$evidence)
"azoxy_links"

#' Measured azoxystrobin in the mesocosm experiment
#'
#' Concentrations of azoxystrobin measured in the water of the 24 mesocosms of
#' [azoxy] (Amador et al. 2024). The fungicide was applied twice, on days 0
#' and 14; depth-integrated water samples were taken on days 0 (after the
#' application), 7, 14 (before and after the second application), 21 and 56
#' in the treated mesocosms, and on days 0, 14 and 56 in the controls, and
#' analysed by liquid chromatography with tandem mass spectrometry.
#'
#' @format A data frame with 126 rows (one per mesocosm and sampling
#'   occasion) and 7 columns:
#' \describe{
#'   \item{habitat}{`"eutrophic_lake"` or `"water_spring"` (character).}
#'   \item{mesocosm}{Number of the mesocosm in the experimental site
#'     (character, `"M01"` to `"M24"`). The counts of [azoxy] identify the
#'     mesocosms by treatment and replicate (`tank`); [azoxy_functions] has
#'     both.}
#'   \item{concentration}{Nominal concentration of azoxystrobin (µg/L); 0 in
#'     the controls.}
#'   \item{day}{Day relative to the first application.}
#'   \item{timing}{On the days of application (0 and 14), whether the sample
#'     was taken `"before"` or `"after"` the application; `NA` on other days.}
#'   \item{azoxystrobin}{Measured concentration (µg/L); `NA` when the sample
#'     has no value (see `flag`).}
#'   \item{flag}{`NA`, or: `"not_detected"` (azoxystrobin not detected;
#'     controls), `"below_0.1"` (reported as below 0.1 µg/L; controls),
#'     `"lost"` (the bottle broke: mesocosm M17 on day 21) or
#'     `"repeated_analysis"` (analysed twice; the value is that of the repeated
#'     analysis).}
#' }
#' @source The laboratory table of the experiment; see
#'   `data-raw/azoxy_exposure.R` in the source of 'cosmet'. Licence CC BY 4.0:
#'   cite the article when you use them.
#' @references
#' Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
#' Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
#' fungicide azoxystrobin in two habitats representative of Mediterranean
#' coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267, 106828.
#' \doi{10.1016/j.aquatox.2023.106828}
#' @seealso [meso_exposure()].
#' @examples
#' head(azoxy_exposure)
#' table(azoxy_exposure$flag, useNA = "ifany")
"azoxy_exposure"

#' A simulated water-sediment study
#'
#' A laboratory study in the style of OECD Test No. 308, simulated with known
#' parameters: two water-sediment systems (a river and a pond) treated once
#' in the water on day 0 and sampled destructively, two vessels per system and
#' time, on days 0, 0.25, 1, 2, 7, 14, 30, 59 and 100. It gives the amounts of
#' the applied substance (`"parent"`) and of its metabolite `"M1"` in the
#' water and in the sediment, as percentages of the applied radioactivity,
#' with values below the limits of detection and quantification marked.
#'
#' The true amounts follow a linear system: the parent degrades in the water
#' and in the sediment and moves between them (the two-compartment model of
#' FOCUS 2014, Level P-II, as in [fit_water_sediment()]); a fraction of what
#' degrades forms M1 in the same compartment, and M1 degrades and moves
#' between the compartments. The parameters (rates per day) are, for the
#' river and the pond: degradation of the parent in the water 0.06 and 0.03,
#' in the sediment 0.02 and 0.012; transfer from the water to the sediment
#' 0.08 and 0.05, and back 0.01 and 0.008; fraction of the degraded parent
#' forming M1, in the water 0.7 and 0.6, in the sediment 0.5 and 0.5;
#' degradation of M1 in the water 0.03 and 0.02, in the sediment 0.015 and
#' 0.01; transfer of M1 from the water to the sediment 0.04 and 0.03, and
#' back 0.01 and 0.008. The measurement error is multiplicative (log-normal,
#' standard deviation 0.06 on the log scale) plus additive (normal, standard
#' deviation 0.3 %).
#'
#' @format A data frame with 144 rows (one per system, day, vessel, substance
#'   and compartment) and 10 columns:
#' \describe{
#'   \item{system}{`"river"` or `"pond"`.}
#'   \item{day}{Days since the application.}
#'   \item{vessel}{Test vessel (each sampled once).}
#'   \item{replicate}{`"A"` or `"B"`.}
#'   \item{substance}{`"parent"` or `"M1"`.}
#'   \item{compartment}{`"water"` or `"sediment"`.}
#'   \item{value}{Amount, % of the applied radioactivity; `NA` for the values
#'     below a limit. At day 0 the sediment and M1 are recorded as 0.}
#'   \item{limit}{`"<LOD"`, `"<LOQ"` or `NA` (quantified).}
#'   \item{lod, loq}{Limits of detection (0.3 %) and quantification (1 %).}
#' }
#' @source Simulated with `data-raw/water_sediment.R`; released with the
#'   package under the MIT licence.
#' @seealso [meso_exposure()], [fit_kinetics()], [fit_water_sediment()],
#'   [plot_mass_balance()].
#' @examples
#' head(water_sediment)
"water_sediment"

#' Simulated multiple-stressor mesocosm experiment
#'
#' Counts of the taxa of a simulated outdoor mesocosm experiment with two
#' stressors in a factorial design: an insecticide (0 or 1 µg/L, applied on
#' day 0) and three temperature regimes (ambient, elevated and heatwaves,
#' applied from day 0 to day 28), six treatments with four replicates (24
#' mesocosms), sampled on days -7, 7, 14, 21, 28, 42 and 56. It shows the
#' structural equation models of designs other than a single concentration
#' series: several stressors and their interactions, groups from any rule,
#' delays between groups and periods of the experiment.
#'
#' The totals of seven groups (phytoplankton, micro- and macrozooplankton,
#' and grazing, shredding, collecting and predatory macroinvertebrates)
#' follow known equations on the log scale, sample after sample: the
#' insecticide lowers the macrozooplankton (-1.2), the shredders (-0.8) and
#' other macroinvertebrates; the heatwaves lower the macrozooplankton (-0.6)
#' and raise the microzooplankton and the phytoplankton; insecticide and
#' heatwaves together lower the macrozooplankton (-0.6) and the shredders
#' (-0.3) more than their separate effects; the stressors act with weights
#' that fall after day 28 (recovery). The macrozooplankton lowers the
#' phytoplankton of the next sample (-0.5) and the microzooplankton (-0.3);
#' the phytoplankton raises the grazers (0.3); grazers (0.4) and collectors
#' (0.3) raise the predators. Each mesocosm has its own level of each group.
#' The counts of each taxon are Poisson draws around its share of the total of
#' its group. All the values are in `data-raw/multistress.R`.
#'
#' @format `multistress`: a data frame with 4032 rows (one per taxon,
#'   mesocosm and day) and 9 columns:
#' \describe{
#'   \item{community}{`"phytoplankton"`, `"zooplankton"` or
#'     `"macroinvertebrates"`.}
#'   \item{taxon}{Taxon.}
#'   \item{mesocosm}{Mesocosm (`"M01"` to `"M24"`).}
#'   \item{treatment}{`"C"` (control), `"I"` (insecticide), `"E"` (elevated
#'     temperature), `"EI"`, `"H"` (heatwaves) or `"HI"`.}
#'   \item{insecticide}{Nominal concentration of the insecticide (µg/L).}
#'   \item{temperature}{Factor: `"ambient"`, `"elevated"` or `"heatwave"`.}
#'   \item{time}{Day relative to the start of the stressors.}
#'   \item{value}{Count: cells/mL (phytoplankton), individuals/L
#'     (zooplankton), individuals per sample (macroinvertebrates). 0 is an
#'     observed absence.}
#'   \item{unit}{Unit of `value`.}
#' }
#'
#' `multistress_traits`: a data frame with 24 rows (one per taxon) and 4
#' columns: `community`, `taxon`, `mass` (typical wet mass of an individual of
#' the zooplankton, mg; `NA` for the other taxa) and `ffg` (functional feeding
#' group of the macroinvertebrates: `"grazers"`, `"shredders"`,
#' `"collectors"` or `"predators"`; `NA` for the other taxa).
#'
#' `multistress_functions`: a data frame with 168 rows (one per mesocosm and
#' day) and 8 columns: `mesocosm`, `treatment`, `insecticide`, `temperature`,
#' `time`, `endpoint` (`"decomposition"`: leaf-litter decomposition, which the
#' shredders and the warming speed up), `value` and `unit` (`"g/day"`).
#' @source Simulated with `data-raw/multistress.R`; released with the package
#'   under the MIT licence.
#' @seealso [assign_groups()], [sem_data()], [sem_scenarios()],
#'   `vignette("sem-designs")`.
#' @examples
#' unique(multistress[c("treatment", "insecticide", "temperature")])
#' multistress_traits[multistress_traits$community == "macroinvertebrates", ]
#' aggregate(value ~ temperature + time, data = multistress_functions, FUN = mean)
#' @name multistress
"multistress"

#' @rdname multistress
#' @format NULL
"multistress_traits"

#' @rdname multistress
#' @format NULL
"multistress_functions"

#' Insecticide and temperature mesocosm experiment of Hermann et al. (2024)
#'
#' Phytoplankton, zooplankton and macroinvertebrates, and the decomposition of
#' leaf litter, in the outdoor mesocosm experiment of Hermann et al. (2024) in
#' central Spain (Alcalá de Henares, 2021): a factorial design of the
#' neonicotinoid insecticide imidacloprid (0 or 1 µg/L, applied on days 0, 14
#' and 28) and three temperature regimes (ambient; elevated, 4 °C above
#' ambient; and three heatwaves of 7 days, 8 °C above the mean ambient
#' temperature, 7 days apart), with four replicates (24 mesocosms of about
#' 850 L). The temperature treatments lasted from day 0 to day 42 (the
#' treatment phase), followed by recovery to day 84. The authors described
#' with a structural equation model (lavaan) effects of both stressors that
#' cascade through the food web.
#' `vignette("sem-glmm")` fits structural equation models with responses of
#' other families (counts, densities, proportions) to these data.
#'
#' @format `hermann2024`: a data frame with 23688 rows (one per taxon,
#'   mesocosm and sampling day) and 10 columns:
#' \describe{
#'   \item{community}{`"phytoplankton"`, `"zooplankton"` or
#'     `"macroinvertebrates"`.}
#'   \item{taxon}{Name of the taxon in the source file (ASCII), such as
#'     `"Daphnia pulex"` or `"Cloeon sp."`.}
#'   \item{mesocosm}{Mesocosm number (`"M01"` to `"M24"`), as in
#'     `hermann2024_functions`.}
#'   \item{code}{Code of the mesocosm in the community tables of the source:
#'     treatment and replicate, such as `"C1HW3"` (see *Mesocosms*).}
#'   \item{treatment}{`"C0A"` (control), `"C0E"` (elevated temperature),
#'     `"C0HW"` (heatwaves), `"C1A"` (imidacloprid), `"C1E"` or `"C1HW"`.}
#'   \item{imidacloprid}{Nominal concentration of imidacloprid (µg/L: 0 or
#'     1).}
#'   \item{temperature}{Factor: `"ambient"`, `"elevated"` or `"heatwaves"`.}
#'   \item{time}{Day relative to the first application of imidacloprid: -1,
#'     10, 24, 38, 52, 66 and 80 for the plankton; -7, 7, 21, 35, 49, 63 and 77
#'     for the macroinvertebrates.}
#'   \item{value}{Density of the taxon (phytoplankton; zooplankton,
#'     individuals/L) or number of individuals (macroinvertebrates, four bottom
#'     traps), as in the source. 0 is a taxon not found in the sample; there
#'     are no missing values. The phytoplankton includes three taxa of
#'     ciliates (see `hermann2024_traits`).}
#'   \item{unit}{`"individuals/L"`, `"individuals/sample"` or `NA` (the
#'     source does not state the unit of the phytoplankton densities).}
#' }
#'
#' `hermann2024_functions`: a data frame with 264 rows (24 mesocosms; six
#' days of microbial decomposition and five of macroinvertebrate feeding) and
#' 8 columns: `mesocosm`, `treatment`, `imidacloprid`, `temperature`, `time`
#' (day of collection: 11, 25, 39, 53, 67 (microbial decomposition only) and
#' 81), `endpoint` (`"microbial_decomposition"`: fine-mesh bags of 500 µm, or
#' `"macroinvertebrate_feeding"`: coarse-mesh bags), `value` (proportion of
#' the initial 2 g of poplar leaves, dry mass, lost in the bag; missing for
#' two samples of `"M18"` that the source leaves without a percentage) and
#' `unit`.
#'
#' `hermann2024_traits`: a data frame with 141 rows (one per taxon) and 3
#' columns: `community`, `taxon` and `taxon_group`, its taxonomic group:
#' `"insects"`, `"crustaceans"`, `"molluscs"`, `"annelids"`, `"flatworms"` or
#' `"mites"` (macroinvertebrates); `"cladocerans"`, `"copepods"` (with the
#' nauplii), `"ostracods"` or `"rotifers"` (zooplankton); `"phytoplankton"`
#' or `"ciliates"` (counted with the phytoplankton).
#'
#' @section Mesocosms:
#' The source codes the mesocosms of the community tables by treatment and
#' replicate number (`"C0A1"`) and those of the other tables by number
#' (`"M01"`). The replicate number is the rank of the mesocosm number within
#' its treatment (`"C0A1"` is the ambient control with the lowest number).
#' This correspondence is not in the source file; the data support it: within
#' treatments and days, the residual correlation between the logarithms of
#' the phytoplankton density and of the chlorophyll-a measured in the morning
#' (in the package must) is 0.49 with it, and at most 0.42 with 2000 random
#' correspondences within treatments.
#'
#' @source Hermann M, Polazzo F, Cherta Cucala L, Crettaz Minaglia MC,
#'   García-Astillero A, Peeters ETHM, Rico A, Van den Brink PJ (2024). Data
#'   supporting: Combined stress of an insecticide and heatwaves or elevated
#'   temperature induce community and food web effects in a Mediterranean
#'   freshwater ecosystem (version V.1). Zenodo.
#'   \doi{10.5281/zenodo.11520459}. Licence CC BY 4.0. Built with
#'   `data-raw/hermann2024.R` from the tables of the source as the R package
#'   must 0.4.0 (<https://github.com/pabloamadorc/must>) distributes them.
#'
#' @references
#' Hermann M, Polazzo F, Cherta L, Crettaz-Minaglia M, García-Astillero A,
#' Peeters ETHM, Rico A, Van den Brink PJ (2024). Combined stress of an
#' insecticide and heatwaves or elevated temperature induce community and food
#' web effects in a Mediterranean freshwater ecosystem. *Water Research* 260,
#' 121903. \doi{10.1016/j.watres.2024.121903}
#' @seealso [assign_groups()], [sem_data()], [fit_sem()], [sem_scenarios()],
#'   `vignette("sem-glmm")`.
#' @examples
#' unique(hermann2024[c("treatment", "imidacloprid", "temperature")])
#' table(hermann2024_traits$community, hermann2024_traits$taxon_group)
#' aggregate(value ~ endpoint + temperature, data = hermann2024_functions, FUN = mean)
#' @name hermann2024
"hermann2024"

#' @rdname hermann2024
#' @format NULL
"hermann2024_functions"

#' @rdname hermann2024
#' @format NULL
"hermann2024_traits"
