# Trophic groups of the structural equation model of Amador et al. (2024),
# the data set `amador2024_groups`.
#
# The article divided the taxa into phytoplankton, microzooplankton,
# macrozooplankton, herbivorous macroinvertebrates, detritivores and predators
# and modelled the total abundance of each group, but it does not list the
# taxa of each group. They were recovered from the table of the model (the
# totals of each group by mesocosm and day): the totals of the taxa below
# equal those of the table exactly for the macroinvertebrates, and within the
# rounding of the counts of `azoxy` (one decimal) for the phytoplankton
# (1.1 %) and the zooplankton (0.9 %). Vorticella, counted in both tables,
# belongs to the phytoplankton in the phytoplankton table and to the
# microzooplankton in the zooplankton table.
#
# Packages used only here: usethis. Run from the package root, in a UTF-8
# locale: Rscript data-raw/amador2024_groups.R

load(file.path("data", "azoxy.rda"))

rotifers <- c("Brachionus angularis", "Brachionus havanensis", "Cephalodella", "Colurella",
              "Euchlanis", "Filinia", "Hexarthra", "Keratella", "Lecane luna",
              "Lecane lunaris", "Lepadella", "Macrochaetus", "Polyarthra", "Synchaeta",
              "Testudinella", "Trichocerca")
microzooplankton <- c(rotifers, "Nauplii", "Hydra", "Vorticella")
detritivores <- c("Dugastella valentina", "Echinogammarus")
predators <- c("Anisoptera", "Colymbetes fuscus (adult)", "Colymbetes fuscus larvae",
               "Dytiscidae (small larva)", "Eretes griseus (adult)", "Eretes griseus larvae",
               "Gerridae", "Notonecta", "Zygoptera")

amador2024_groups <- unique(azoxy[c("community", "taxon")])
amador2024_groups$group <- with(amador2024_groups, ifelse(
  community == "phytoplankton", "phytoplankton",
  ifelse(community == "zooplankton",
         ifelse(taxon %in% microzooplankton, "microzooplankton", "macrozooplankton"),
         ifelse(taxon %in% detritivores, "detritivores",
                ifelse(taxon %in% predators, "predators", "herbivores")))))
amador2024_groups <- amador2024_groups[order(amador2024_groups$community,
                                             amador2024_groups$taxon, method = "radix"), ]
rownames(amador2024_groups) <- NULL

stopifnot(
  nrow(amador2024_groups) == 108L,
  all(microzooplankton %in% amador2024_groups$taxon[amador2024_groups$community == "zooplankton"]),
  all(c(detritivores, predators) %in%
        amador2024_groups$taxon[amador2024_groups$community == "macroinvertebrates"]),
  identical(as.vector(table(amador2024_groups$group)[c("phytoplankton", "microzooplankton",
                                                       "macrozooplankton", "herbivores",
                                                       "detritivores", "predators")]),
            c(45L, 19L, 15L, 18L, 2L, 9L))
)
usethis::use_data(amador2024_groups, overwrite = TRUE, compress = "xz")
