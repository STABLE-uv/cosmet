# Traits and potential trophic links of the taxa of `azoxy`, the data sets
# `azoxy_traits` and `azoxy_links`, from the R packages bmassa and bwebs.
#
# * Individual masses: bmassa 0.7.0 (Amador Crespo and Rico), the typical wet
#   mass (mg) of an individual (a cell for the phytoplankton) of each taxon,
#   from its models without lengths, with the classification of the taxa that
#   bmassa ships for this experiment (inst/extdata/azoxystrobin/taxa.csv,
#   Catalogue of Life) and the life stages of its vignette "azoxystrobin".
#   bmassa leaves out Vorticella, "Coccal colony" and Pleurogyra (no taxon or
#   no classification): their mass is NA.
# * Diets and links: bwebs 0.8.0 (Amador Crespo and Rico), with the registries
#   of Gray et al. (2015) and GATEWAy (Brose et al. 2019) that it ships and its
#   default matching rule. The diet of every consumer is the share of each type
#   of resource in the studies of the registries that record its taxon
#   (diet_profiles()); the links are the potential links of the metaweb
#   (build_metaweb()), inferred from published interactions with taxonomic
#   generalisation, not observed in the mesocosms. Phytoplankton are producers;
#   the ciliates counted with the phytoplankton (Ciliophora, Vorticella) are
#   consumers; a node for detritus is added as a resource and its links are not
#   kept.
#
# Packages used only here: bmassa (0.7.0) and bwebs (0.8.0), from GitHub
# (STABLE-uv/bmassa, STABLE-uv/bwebs), and usethis. Run from the package root,
# in a UTF-8 locale: Rscript data-raw/azoxy_traits.R

stopifnot(utils::packageVersion("bmassa") == "0.7.0",
          utils::packageVersion("bwebs") == "0.8.0")
load(file.path("data", "azoxy.rda"))

# Taxon units of azoxy and their identifiers in bmassa (as in its vignette)
units <- unique(azoxy[c("community", "taxon")])
units$taxon_id <- gsub("^_+|_+$", "", gsub("[^a-z0-9]+", "_", tolower(units$taxon)))
nm <- units$taxon
units$life_stage <- ifelse(grepl("\\(adult\\)$", nm), "adult",
                    ifelse(grepl("larva", nm), "larva",
                    ifelse(grepl(" pupa$", nm), "pupa",
                    ifelse(nm == "Nauplii", "nauplius", NA_character_))))

taxa <- utils::read.csv(system.file("extdata", "azoxystrobin", "taxa.csv", package = "bmassa"),
                        colClasses = "character")
tx <- taxa
tx$life_stage <- units$life_stage[match(tx$taxon_id, units$taxon_id)]
tx$count_unit <- ifelse(tx$broad_group == "phytoplankton", "cell", "individual")

# 1. Typical individual mass of each taxon (one abundance of 1 per taxon)
ab <- data.frame(site = "s", date = 0, taxon_id = tx$taxon_id, abundance = 1,
                 per = unname(c(phytoplankton = "mL", zooplankton = "L",
                                macroinvertebrate = "600 cm2")[tx$broad_group]))
est <- as.data.frame(bmassa::estimate_biomass(ab, tx))
stopifnot(all(est$unit == "mg"), all(est$currency == "wet_mass"))
k <- match(units$taxon_id, est$taxon_id)

# 2. Nodes of the food web and metaweb
k_tx <- match(units$taxon_id, tx$taxon_id)
txu <- tx[k_tx, ]
nodes <- data.frame(
  node_id = paste(units$community, units$taxon_id, sep = ":"),
  taxon = ifelse(is.na(txu$col_name), units$taxon, txu$col_name),
  rank = ifelse(is.na(txu$col_rank), "informal", txu$col_rank),
  role = ifelse(units$community == "phytoplankton" &
                  !units$taxon %in% c("Ciliophora", "Vorticella"), "producer", "consumer"),
  node_type = "taxon", genus = txu$genus, subfamily = NA_character_, family = txu$family,
  order = txu$order, class = txu$class, phylum = txu$phylum, life_stage = units$life_stage,
  alias = NA_character_, stringsAsFactors = FALSE)
nodes <- rbind(nodes, data.frame(
  node_id = "detritus", taxon = "Detritus", rank = "informal", role = "detritus",
  node_type = "non_taxonomic", genus = NA, subfamily = NA, family = NA, order = NA, class = NA,
  phylum = NA, life_stage = NA, alias = "detritus", stringsAsFactors = FALSE))
registry <- bwebs::combine_registries(bwebs::gray2015, bwebs::gateway)
metaweb <- bwebs::build_metaweb(bwebs::prepare_nodes(nodes), registry)
prof <- metaweb$profiles$nodes
kp <- match(nodes$node_id[seq_len(nrow(units))], prof$node_id)

azoxy_traits <- data.frame(
  community = units$community, taxon = units$taxon,
  mass = est$ind_median[k], mass_lower = est$ind_lower[k], mass_upper = est$ind_upper[k],
  mass_level = est$match_level[k],
  animal = prof$animal[kp], producer = prof$producer[kp], macrophyte = prof$macrophyte[kp],
  microbe = prof$microbe[kp], detritus = prof$detritus[kp],
  diet_category = prof$category[kp], diet_level = prof$level[kp],
  diet_studies = as.integer(prof$n_studies[kp]), stringsAsFactors = FALSE)
azoxy_traits <- azoxy_traits[order(azoxy_traits$community, azoxy_traits$taxon,
                                   method = "radix"), ]
rownames(azoxy_traits) <- NULL
shares <- c("animal", "producer", "macrophyte", "microbe", "detritus")
ok <- !is.na(azoxy_traits$animal)
stopifnot(nrow(azoxy_traits) == 108L,
          sum(is.na(azoxy_traits$mass)) == 4L,
          all(abs(rowSums(azoxy_traits[ok, shares]) - 1) < 1e-8),
          all(azoxy_traits$community[!ok] == "phytoplankton" |
                azoxy_traits$taxon[!ok] %in% c("Hydra", "Vorticella")))

# 3. Potential links among the taxa (without the detritus and cannibalism)
e <- metaweb$edges
e <- e[e$resource != "detritus" & e$consumer != "detritus" & e$resource != e$consumer, ]
split_id <- function(id) {
  i <- match(id, nodes$node_id)
  list(community = units$community[i], taxon = units$taxon[i])
}
r <- split_id(e$resource)
cc <- split_id(e$consumer)
azoxy_links <- data.frame(
  resource_community = r$community, resource = r$taxon,
  consumer_community = cc$community, consumer = cc$taxon,
  evidence = e$evidence_class, n_sources = as.integer(e$n_sources), stringsAsFactors = FALSE)
azoxy_links <- azoxy_links[order(azoxy_links$consumer_community, azoxy_links$consumer,
                                 azoxy_links$resource_community, azoxy_links$resource,
                                 method = "radix"), ]
rownames(azoxy_links) <- NULL
stopifnot(!anyNA(azoxy_links[c("resource", "consumer")]),
          !anyDuplicated(azoxy_links[c("resource_community", "resource",
                                       "consumer_community", "consumer")]))

usethis::use_data(azoxy_traits, overwrite = TRUE, compress = "xz")
usethis::use_data(azoxy_links, overwrite = TRUE, compress = "xz")
