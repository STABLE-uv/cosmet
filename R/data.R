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
#'     mesocosms by treatment and replicate (`tank`); the correspondence
#'     between both numberings is not recorded.}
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
