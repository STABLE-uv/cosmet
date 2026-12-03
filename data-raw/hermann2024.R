# Builds `data/hermann2024.rda`, `data/hermann2024_functions.rda` and
# `data/hermann2024_traits.rda` from the mesocosm experiment of Hermann et al.
# (2024).
#
# Source: the data sets hermann_zooplankton, hermann_phytoplankton,
#   hermann_macroinvertebrates, hermann_water_quality and hermann_leaf_litter
#   of the R package must 0.4.0 (https://github.com/pabloamadorc/must, commit
#   77581ee, files data/*.rda, MD5 sums checked below), which its script
#   data-raw/hermann_2024.R builds from the file
#   CombinedStressInsecticideTemperature_Hermann_et_al.(2024).xlsx (MD5
#   3a13c7c883d6f3a1a5c5d9f93d66d944) of Hermann, M., Polazzo, F., Cherta
#   Cucala, L., Crettaz Minaglia, M. C., Garcia-Astillero, A., Peeters,
#   E. T. H. M., Rico, A., & Van den Brink, P. J. (2024). Data supporting:
#   Combined stress of an insecticide and heatwaves or elevated temperature
#   induce community and food web effects in a Mediterranean freshwater
#   ecosystem (version V.1). Zenodo. https://doi.org/10.5281/zenodo.11520459
# Licence: CC BY 4.0 (record above).
# Article: Hermann, M., Polazzo, F., Cherta, L., Crettaz-Minaglia, M.,
#   Garcia-Astillero, A., Peeters, E. T. H. M., Rico, A., & Van den Brink,
#   P. J. (2024). Combined stress of an insecticide and heatwaves or elevated
#   temperature induce community and food web effects in a Mediterranean
#   freshwater ecosystem. Water Research, 260, 121903.
#   https://doi.org/10.1016/j.watres.2024.121903
#
# Decisions:
# * Mesocosms. The community tables of the source code each mesocosm by its
#   treatment and replicate number ("C0A1"); the other tables by its number
#   ("M01" to "M24"). The replicate number is the rank of the mesocosm number
#   within its treatment: "C0A1" is the ambient control with the lowest
#   number. This correspondence is not in the source file. The data support
#   it: within treatments and days, the residual correlation between the log
#   phytoplankton density and the log chlorophyll-a of the morning is 0.49
#   with it, against at most 0.42 (99th percentile 0.32) with 2000 random
#   correspondences within treatments; checked at the end of this script.
# * Communities in long format, one row per sample and taxon, with the taxon
#   names of the source (ASCII, as must keeps them) and the zeros of the
#   source (taxa not found). Days as in the source: plankton -1, 10, 24, 38,
#   52, 66 and 80; macroinvertebrates -7, 7, 21, 35, 49, 63 and 77.
# * Units: zooplankton individuals/L and macroinvertebrates individuals per
#   sample (four bottom traps), as must documents them; the source does not
#   state the unit of the phytoplankton densities (NA).
# * Stressors: imidacloprid as its nominal concentration (0 or 1 ug/L) and
#   temperature as a factor (ambient, elevated, heatwaves); treatments named
#   as in the source ("C0A" control, "C1HW" imidacloprid and heatwaves).
# * Functions: the proportion of the initial 2 g of leaf dry mass lost in
#   fine-mesh bags (microbial decomposition) and coarse-mesh bags
#   (macroinvertebrate feeding), the percentage of the source divided by 100;
#   the two samples of M18 without a percentage stay missing.
# * Traits: the taxonomic group of each taxon (insects, crustaceans,
#   molluscs, annelids, flatworms and mites; cladocerans, copepods with their
#   nauplii, ostracods and rotifers; phytoplankton and the ciliates counted
#   with it).
#
# Packages used by this script only: usethis. Run from the package root, with
# the must repository at `must_dir`: Rscript data-raw/hermann2024.R

must_dir <- file.path("..", "must", "data")
files <- c(
  hermann_zooplankton = "22a1f9efa1d945418c229b66611c2059",
  hermann_phytoplankton = "ceb48083e85dc1bbced1c963e9ee4a68",
  hermann_macroinvertebrates = "6c33503c7b4f194ea5eced9f371c02c3",
  hermann_water_quality = "f02dac9b47a7cd85d37b9a5c9a7b0fc1",
  hermann_leaf_litter = "4012d1df64c32b232b26ab6097e608c5"
)
src <- new.env()
for (nm in names(files)) {
  path <- file.path(must_dir, paste0(nm, ".rda"))
  stopifnot(unname(tools::md5sum(path)) == files[[nm]])
  load(path, envir = src)
}

temperature_levels <- c("ambient", "elevated", "heatwaves")
code_of <- c(ambient = "A", elevated = "E", heatwaves = "HW")
treatment_of <- function(imidacloprid, temperature) {
  paste0(ifelse(imidacloprid == "applied", "C1", "C0"), code_of[temperature])
}

# Mesocosm numbers and their treatments (the same in all the numbered tables,
# as must checks)
wq <- src$hermann_water_quality
numbered <- unique(wq[c("mesocosm", "imidacloprid", "temperature")])
numbered$treatment <- treatment_of(numbered$imidacloprid, numbered$temperature)
numbered <- numbered[order(numbered$treatment, numbered$mesocosm, method = "radix"), ]
numbered$replicate <- stats::ave(seq_len(nrow(numbered)), numbered$treatment, FUN = seq_along)
stopifnot(nrow(numbered) == 24L, all(table(numbered$treatment) == 4L))
mesocosm_of <- stats::setNames(numbered$mesocosm,
                               paste0(numbered$treatment, numbered$replicate))

# Communities -----------------------------------------------------------------
long_community <- function(x, community, unit) {
  taxa <- attr(x, "taxa")
  stopifnot(!is.null(taxa), all(names(taxa) %in% names(x)))
  treatment <- sub("[0-9]+$", "", x$mesocosm)
  stopifnot(all(treatment == treatment_of(x$imidacloprid, x$temperature)),
            all(x$mesocosm %in% names(mesocosm_of)))
  out <- do.call(rbind, lapply(names(taxa), function(col) {
    data.frame(community = community, taxon = unname(taxa[[col]]),
               mesocosm = unname(mesocosm_of[x$mesocosm]), code = x$mesocosm,
               treatment = treatment,
               imidacloprid = ifelse(x$imidacloprid == "applied", 1, 0),
               temperature = x$temperature, time = as.numeric(x$day), value = x[[col]],
               unit = unit, stringsAsFactors = FALSE)
  }))
  out
}
hermann2024 <- rbind(
  long_community(src$hermann_phytoplankton, "phytoplankton", NA_character_),
  long_community(src$hermann_zooplankton, "zooplankton", "individuals/L"),
  long_community(src$hermann_macroinvertebrates, "macroinvertebrates", "individuals/sample")
)
hermann2024$temperature <- factor(hermann2024$temperature, levels = temperature_levels)
hermann2024 <- hermann2024[order(match(hermann2024$community,
                                       c("phytoplankton", "zooplankton", "macroinvertebrates")),
                                 hermann2024$taxon, hermann2024$mesocosm, hermann2024$time,
                                 method = "radix"), ]
rownames(hermann2024) <- NULL
stopifnot(nrow(hermann2024) == (91L + 21L + 29L) * 168L, !anyNA(hermann2024$value),
          !anyDuplicated(hermann2024[c("community", "taxon", "mesocosm", "time")]))
# the treatment of a mesocosm number is the same in the communities as in the
# numbered tables
k <- match(hermann2024$mesocosm, numbered$mesocosm)
stopifnot(all(hermann2024$treatment == numbered$treatment[k]))

# Functions (leaf litter) -------------------------------------------------------
lit <- src$hermann_leaf_litter
hermann2024_functions <- data.frame(
  mesocosm = lit$mesocosm,
  treatment = treatment_of(lit$imidacloprid, lit$temperature),
  imidacloprid = ifelse(lit$imidacloprid == "applied", 1, 0),
  temperature = factor(lit$temperature, levels = temperature_levels),
  time = as.numeric(lit$day),
  endpoint = ifelse(lit$process == "microbial", "microbial_decomposition",
                    "macroinvertebrate_feeding"),
  value = lit$mass_loss_percent / 100,
  unit = "proportion of initial mass",
  stringsAsFactors = FALSE
)
hermann2024_functions <- hermann2024_functions[
  order(hermann2024_functions$endpoint, hermann2024_functions$mesocosm,
        hermann2024_functions$time, method = "radix"), ]
rownames(hermann2024_functions) <- NULL
stopifnot(nrow(hermann2024_functions) == 264L, sum(is.na(hermann2024_functions$value)) == 2L,
          all(hermann2024_functions$value > 0 & hermann2024_functions$value < 1, na.rm = TRUE))

# Traits: taxonomic groups ----------------------------------------------------
macro_groups <- c(
  "Erpobdella sp." = "annelids", "Lumbriculidae" = "annelids", "Hydracarina" = "mites",
  "Sphaeriidae" = "molluscs", "Elmidae adult" = "insects", "Elmidae larvae" = "insects",
  "Echinogammarus" = "crustaceans", "Chironomini" = "insects", "Culicidae" = "insects",
  "Diptera pupa" = "insects", "Orthocladiinae" = "insects", "Caenidae" = "insects",
  "Cloeon sp." = "insects", "Heptageniidae" = "insects", "Ancylidae" = "molluscs",
  "Hydrobiidae" = "molluscs", "Physella acuta" = "molluscs", "Planorbidae" = "molluscs",
  "Notonectidae" = "insects", "Anisoptera I (green)" = "insects", "Zygoptera" = "insects",
  "Dugesia sp." = "flatworms", "Polycelis sp." = "flatworms",
  "Leptoceridae (stone house)" = "insects", "Leptoceridae (wood house)" = "insects",
  "Lymnaeidae" = "molluscs", "Tanypodinae" = "insects", "Chaoborus sp." = "insects",
  "Beetle (big)" = "insects"
)
zoo_groups <- c(
  "Daphnia pulex" = "cladocerans", "Simocephalus sp" = "cladocerans",
  "Chydorus sp" = "cladocerans", "Ciclopoida" = "copepods", "Calanoida" = "copepods",
  "Ostracoda" = "ostracods", "Daphnia longispina" = "cladocerans", "Alona" = "cladocerans",
  "Alonella" = "cladocerans", "Ceriodaphnia" = "cladocerans", "Nauplii" = "copepods",
  "Keratella quadrata" = "rotifers", "Lecanidae" = "rotifers", "Lepadella" = "rotifers",
  "Testudinella" = "rotifers", "Polyarthra" = "rotifers", "Brachionus" = "rotifers",
  "Squatinella" = "rotifers", "Ascomorpha" = "rotifers", "Trichocerca" = "rotifers",
  "Cephalodella" = "rotifers"
)
phyto_taxa <- unname(attr(src$hermann_phytoplankton, "taxa"))
ciliates <- c("Ciliates 1", "Ciliates 2", "Vorticella")
stopifnot(all(ciliates %in% phyto_taxa),
          setequal(names(macro_groups), attr(src$hermann_macroinvertebrates, "taxa")),
          setequal(names(zoo_groups), attr(src$hermann_zooplankton, "taxa")))
hermann2024_traits <- rbind(
  data.frame(community = "phytoplankton", taxon = phyto_taxa,
             taxon_group = ifelse(phyto_taxa %in% ciliates, "ciliates", "phytoplankton"),
             stringsAsFactors = FALSE),
  data.frame(community = "zooplankton", taxon = names(zoo_groups),
             taxon_group = unname(zoo_groups), stringsAsFactors = FALSE),
  data.frame(community = "macroinvertebrates", taxon = names(macro_groups),
             taxon_group = unname(macro_groups), stringsAsFactors = FALSE)
)
hermann2024_traits <- hermann2024_traits[
  order(match(hermann2024_traits$community, c("phytoplankton", "zooplankton",
                                              "macroinvertebrates")),
        hermann2024_traits$taxon, method = "radix"), ]
rownames(hermann2024_traits) <- NULL
stopifnot(nrow(hermann2024_traits) == 141L,
          setequal(paste(hermann2024_traits$community, hermann2024_traits$taxon),
                   unique(paste(hermann2024$community, hermann2024$taxon))))

# Check of the correspondence of the mesocosms ----------------------------------
# Residual correlation (within treatment and day) between the log phytoplankton
# density and the log morning chlorophyll-a, with the correspondence above and
# with random ones within treatments.
phyto <- src$hermann_phytoplankton
phyto <- phyto[phyto$day %in% c(10, 24, 38, 52, 66, 80), ]
morning <- wq[wq$time_of_day == "morning", ]
resid_cor <- function(map) {
  m <- map[phyto$mesocosm]
  k <- match(paste(m, phyto$day), paste(morning$mesocosm, morning$day))
  tr <- sub("[0-9]+$", "", phyto$mesocosm)
  a <- log(phyto$total_density)
  b <- log(morning$chlorophyll_a[k])
  stats::cor(a - stats::ave(a, tr, phyto$day), b - stats::ave(b, tr, phyto$day))
}
observed <- resid_cor(mesocosm_of)
set.seed(20261203)
random_cor <- replicate(2000, {
  map <- mesocosm_of
  for (tr in unique(numbered$treatment)) {
    codes <- paste0(tr, 1:4)
    map[codes] <- sample(map[codes])
  }
  resid_cor(map)
})
cat(sprintf(paste("Residual correlation with the correspondence: %.2f; random ones: 99th",
                  "percentile %.2f, maximum %.2f\n"),
            observed, stats::quantile(random_cor, 0.99), max(random_cor)))
stopifnot(observed > max(random_cor))

usethis::use_data(hermann2024, hermann2024_functions, hermann2024_traits, overwrite = TRUE,
                  compress = "xz")
