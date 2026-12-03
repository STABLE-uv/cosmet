# assign_groups(), group_totals() and group_links()

traits_small <- function() {
  data.frame(
    community = c("phytoplankton", "zooplankton", "zooplankton", "zooplankton",
                  "macroinvertebrates", "macroinvertebrates", "macroinvertebrates",
                  "macroinvertebrates", "macroinvertebrates", "fish"),
    taxon = c("Alga", "Rotifer", "Daphnia", "Unknown", "Grazer", "Shredder", "Hunter",
              "Mixed", "Tied", "Gambusia"),
    mass = c(1e-7, 0.001, 0.04, NA, 1, 2, 5, 1, 1, 100),
    animal = c(NA, NA, NA, NA, 0.1, 0.1, 0.8, 0.4, 0.2, NA),
    producer = c(NA, NA, NA, NA, 0.6, 0.1, 0.1, 0.3, 0.4, NA),
    macrophyte = c(NA, NA, NA, NA, 0.1, 0, 0, 0, 0, NA),
    microbe = c(NA, NA, NA, NA, 0, 0.2, 0, 0, 0.1, NA),
    detritus = c(NA, NA, NA, NA, 0.2, 0.6, 0.1, 0.3, 0.3, NA),
    stringsAsFactors = FALSE)
}

rules_small <- function(min_share = 0) {
  amador2024_rules(size_threshold = 0.005, min_share = min_share)
}

test_that("assign_groups() applies the rules of each community", {
  g <- assign_groups(traits_small(), rules_small())
  expect_identical(g$taxon, traits_small()$taxon)
  expect_identical(g$group, c("phytoplankton", "microzooplankton", "macrozooplankton", NA,
                              "herbivores", "detritivores", "predators", "predators", NA, NA))
  expect_identical(g$basis, c("community", "size", "size", NA, "diet", "diet", "diet", "diet",
                              NA, NA))
  expect_identical(g$status, c("assigned", "assigned", "assigned", "no_size", "assigned",
                               "assigned", "assigned", "assigned", "tied_diet",
                               "other_community"))
  # plants = producers + macrophytes, detritus = detritus + microbes
  expect_equal(g$plant[5], 0.7)
  expect_equal(g$detritus[6], 0.8)
  expect_equal(g$share[c(5, 6, 7, 8)], c(0.7, 0.8, 0.8, 0.4))
})

test_that("assign_groups() returns zero rows for zero taxa", {
  g <- assign_groups(traits_small()[0, ], rules_small())
  full <- assign_groups(traits_small(), rules_small())
  expect_identical(nrow(g), 0L)
  expect_identical(names(g), names(full))
  expect_identical(vapply(g, typeof, ""), vapply(full, typeof, ""))
})

test_that("min_share leaves mixed diets without a group or in `mixed`", {
  g <- assign_groups(traits_small(), rules_small(min_share = 0.5))
  expect_true(is.na(g$group[8]))
  expect_identical(g$status[8], "mixed_diet")
  expect_match(g$reason[8], "0.40 \\(animal\\)")
  expect_identical(g$group[5:7], c("herbivores", "detritivores", "predators"))
  r <- rules_small()
  r$macroinvertebrates <- rule_diet(c(animal = "predators", plant = "herbivores",
                                      detritus = "detritivores"), min_share = 0.5,
                                    mixed = "omnivores")
  g2 <- assign_groups(traits_small(), r)
  expect_identical(g2$group[8:9], c("omnivores", "omnivores"))
  expect_identical(g2$status[8:9], c("assigned", "assigned"))
  expect_match(g2$reason[9], "equal largest shares")
})

test_that("shares are divided by their sum and the short diet columns work", {
  tr <- data.frame(community = "macroinvertebrates", taxon = c("a", "b"),
                   animal = c(2, 0), plant = c(1, 3), detritus = c(1, 1))
  g <- assign_groups(tr, rules_small()["macroinvertebrates"])
  expect_identical(g$group, c("predators", "herbivores"))
  expect_equal(g$share, c(0.5, 0.75))
})

test_that("size classes, a column of traits and the whole community work for any community", {
  tr <- data.frame(community = c("zoo", "zoo", "zoo", "zoo", "inv", "inv", "inv", "alg"),
                   taxon = letters[1:8], length = c(0.1, 0.5, 1, 2, NA, NA, NA, NA),
                   ffg = c(NA, NA, NA, NA, "shredders", NA, "grazers", NA),
                   stringsAsFactors = FALSE)
  rules <- list(zoo = rule_size(c(0.5, 1), c("small", "medium", "large"), size_col = "length"),
                inv = rule_trait("ffg"), alg = rule_community("algae"))
  g <- assign_groups(tr, rules)
  # equal to a break goes to the next class
  expect_identical(g$group, c("small", "medium", "large", "large", "shredders", NA, "grazers",
                              "algae"))
  expect_identical(g$basis, c("size", "size", "size", "size", "trait", NA, "trait",
                              "community"))
  expect_identical(g$status[6], "no_trait")
  expect_equal(g$size[1:4], tr$length[1:4])
})

test_that("manual groups take precedence", {
  man <- data.frame(community = c("zooplankton", "fish"), taxon = c("Unknown", "Gambusia"),
                    group = c("microzooplankton", "fish"))
  g <- assign_groups(traits_small(), rules_small(), manual = man)
  expect_identical(g$group[c(4, 10)], c("microzooplankton", "fish"))
  expect_identical(g$basis[c(4, 10)], c("manual", "manual"))
  expect_identical(g$status[c(4, 10)], c("assigned", "assigned"))
  # all the zooplankton in manual: no rule needed
  tr <- traits_small()[traits_small()$community == "zooplankton", ]
  g2 <- assign_groups(tr, list(), manual = data.frame(taxon = tr$taxon, group = "zoo"))
  expect_identical(unique(g2$group), "zoo")
})

test_that("assign_groups() and the rules report what they need", {
  tr <- traits_small()
  expect_error(assign_groups(tr), "rules", class = "cosmet_error_input")
  expect_error(assign_groups(tr, rule_community("x")), "list of rules",
               class = "cosmet_error_input")
  expect_error(assign_groups(tr, list(rule_community("x"))), "one name per rule",
               class = "cosmet_error_input")
  expect_error(assign_groups(tr, list(zooplankon = rule_community("x"))), "zooplankon",
               class = "cosmet_error_input")
  expect_error(amador2024_rules(min_share = 0), "size_threshold", class = "cosmet_error_input")
  expect_error(amador2024_rules(size_threshold = 0.005), "min_share",
               class = "cosmet_error_input")
  expect_error(rule_size(c(1, 0.5), c("a", "b", "c")), "increasing", class = "cosmet_error_input")
  expect_error(rule_size(0.5, "a"), "2 different", class = "cosmet_error_input")
  expect_error(rule_diet(c(animal = "p", plant = "h"), min_share = 0), "named",
               class = "cosmet_error_input")
  expect_error(rule_diet(c(animal = "p", plant = "h", detritus = "d")), "min_share",
               class = "cosmet_error_input")
  expect_error(assign_groups(tr[, c("community", "taxon", "mass")], rules_small()),
               "diets", class = "cosmet_error_input")
  expect_error(assign_groups(tr, list(fish = rule_trait("ffg"))), "ffg",
               class = "cosmet_error_input")
  tr2 <- rbind(tr, tr[2, ])
  expect_error(assign_groups(tr2, rules_small()), "one row per", class = "cosmet_error_input")
  # a taxon in two communities needs the community in `manual`
  tr3 <- tr
  tr3$taxon[1] <- "Rotifer"
  expect_error(assign_groups(tr3, rules_small(),
                             manual = data.frame(taxon = "Rotifer", group = "x")),
               "more than one community", class = "cosmet_error_input")
  expect_output(print(rule_size(0.005, c("micro", "macro"))), "< 0.005: micro")
})

test_that("the groups from the traits of the example follow the size gap", {
  g <- assign_groups(azoxy_traits, rules_small())
  zoo <- g[g$community == "zooplankton", ]
  ref <- amador2024_groups[amador2024_groups$community == "zooplankton", ]
  m <- merge(zoo, ref, by = "taxon", suffixes = c("", "_2024"))
  diff <- m$taxon[!is.na(m$group) & m$group != m$group_2024]
  # Hydra is larger than the cladocerans; Vorticella has no mass
  expect_identical(diff, "Hydra")
  expect_identical(g$status[g$community == "zooplankton" & g$taxon == "Vorticella"], "no_size")
})

test_that("group_totals() adds up the values of each group and sample", {
  zoo <- azoxy_communities()["zooplankton"]
  tot <- group_totals(zoo, amador2024_groups, measure = "abundance")
  expect_s3_class(tot, "meso_group_totals")
  expect_identical(attr(tot, "measure"), "abundance")
  expect_identical(nrow(tot), 2L * 24L * 5L)
  a <- azoxy[azoxy$community == "zooplankton" & azoxy$tank == "W-200-2" & azoxy$day == 7, ]
  micro <- amador2024_groups$taxon[amador2024_groups$group == "microzooplankton"]
  expect_equal(tot$value[tot$group == "microzooplankton" & tot$mesocosm == "W-200-2" &
                           tot$time == 7], sum(a$abundance[a$taxon %in% micro]))
  expect_identical(unique(tot$unit), "individuals/L")
  expect_identical(unique(tot$n_taxa[tot$group == "microzooplankton"]), 19L)
  expect_identical(unique(tot$status), "complete")
  # same totals as the table of the model of the article (macroinvertebrates exactly)
  mac <- group_totals(azoxy_communities()["macroinvertebrates"], amador2024_groups,
                      measure = "abundance")
  k <- function(g, m, t) mac$value[mac$group == g & mac$mesocosm == m & mac$time == t]
  expect_identical(k("herbivores", "S-0-1", 7), 120)
  expect_identical(k("predators", "W-20-3", 7), 8)
})

test_that("biomass multiplies by the mass of each taxon", {
  d <- data.frame(mesocosm = c("C1", "C1", "T1", "T1"), time = 1, treatment = c("c", "c", "t", "t"),
                  taxon = c("a", "b", "a", "b"), value = c(10, 2, 0, 4))
  md <- meso_data(d, control = "c", zero_fill = FALSE, unit = "individuals/L")
  groups <- data.frame(taxon = c("a", "b"), group = "g")
  tot <- group_totals(md, groups, measure = "biomass",
                      masses = data.frame(taxon = c("a", "b"), mass = c(0.5, 2)),
                      mass_unit = "mg")
  expect_equal(tot$value, c(10 * 0.5 + 2 * 2, 0 + 4 * 2))
  expect_identical(unique(tot$unit), "mg/L")
  # an absent taxon weighs nothing even without a mass
  d2 <- d
  d2$value[d2$taxon == "a"] <- 0
  md2 <- meso_data(d2, control = "c", zero_fill = FALSE)
  tot2 <- group_totals(md2, groups, measure = "biomass",
                       masses = data.frame(taxon = c("a", "b"), mass = c(NA, 2)),
                       mass_unit = "mg")
  expect_equal(tot2$value, c(4, 8))
  expect_identical(unique(tot2$unit), "mg")
  expect_error(group_totals(md, groups, measure = "biomass",
                            masses = data.frame(taxon = c("a", "b"), mass = c(NA, 2)),
                            mass_unit = "mg"), "No mass for 'a'", class = "cosmet_error_input")
  expect_error(group_totals(md, groups, measure = "biomass",
                            masses = data.frame(taxon = c("a", "b"), mass = c(1, 2))),
               "mass_unit", class = "cosmet_error_input")
})

test_that("unknown values give unknown totals unless na_rm = TRUE", {
  d <- data.frame(mesocosm = c("C1", "C1", "T1", "T1"), time = 1, treatment = c("c", "c", "t", "t"),
                  taxon = c("a", "b", "a", "b"), value = c(10, NA, 1, 4))
  md <- meso_data(d, control = "c", zero_fill = FALSE)
  groups <- data.frame(taxon = c("a", "b"), group = "g")
  tot <- group_totals(md, groups, measure = "abundance")
  expect_identical(tot$value, c(NA, 5))
  expect_identical(tot$status, c("missing", "complete"))
  tot2 <- group_totals(md, groups, measure = "abundance", na_rm = TRUE)
  expect_identical(tot2$value, c(10, 5))
  expect_identical(tot2$status, c("partial", "complete"))
  expect_identical(tot2$n_missing, c(1L, 0L))
})

test_that("taxa without a group are left out with a warning", {
  zoo <- azoxy_communities()["zooplankton"]
  g <- amador2024_groups
  g$group[g$taxon == "Hydra"] <- NA
  expect_warning(tot <- group_totals(zoo, g, measure = "abundance"),
                 "Hydra \\(zooplankton\\)", class = "cosmet_warning_unassigned")
  expect_identical(attr(tot, "unassigned")$taxon, "Hydra")
})

test_that("group_totals() checks its inputs", {
  comm <- azoxy_communities()
  expect_error(group_totals(comm, amador2024_groups), "measure", class = "cosmet_error_input")
  expect_error(group_totals(unname(comm), amador2024_groups, measure = "abundance"),
               "different name", class = "cosmet_error_input")
  expect_error(group_totals(list(fish = comm[[1]]), amador2024_groups, measure = "abundance"),
               "community 'fish'", class = "cosmet_error_input")
  g <- amador2024_groups
  g$group[g$taxon == "Daphnia_sp"] <- "phytoplankton"
  expect_error(group_totals(comm, g, measure = "abundance"), "more than one community",
               class = "cosmet_error_input")
})

test_that("group_links() counts the links between groups", {
  groups <- data.frame(taxon = c("a1", "a2", "h1", "h2", "p1"),
                       group = c("phytoplankton", "phytoplankton", "herbivores", "herbivores",
                                 "predators"))
  links <- data.frame(resource = c("a1", "a2", "a1", "h1", "h2", "h1", "x"),
                      consumer = c("h1", "h1", "h2", "p1", "p1", "h2", "p1"))
  gl <- group_links(links, groups)
  expect_identical(gl$resource_group, c("phytoplankton", "herbivores", "herbivores"))
  expect_identical(gl$consumer_group, c("herbivores", "herbivores", "predators"))
  expect_identical(gl$n_links, c(3L, 1L, 2L))
  expect_identical(gl$n_consumers, c(2L, 1L, 1L))
  expect_equal(gl$prop_consumers, c(1, 0.5, 1))
  expect_equal(gl$prop_resources, c(1, 0.5, 1))
  expect_identical(gl$within, c(FALSE, TRUE, FALSE))
  expect_identical(attr(gl, "unassigned"), "x")
})

test_that("group_links() uses the communities when the groups have them", {
  g <- assign_groups(azoxy_traits, rules_small())
  gl <- group_links(azoxy_links, g)
  expect_true(all(c("resource_group", "consumer_group", "prop_consumers") %in% names(gl)))
  expect_false(anyDuplicated(gl[c("resource_group", "consumer_group")]) > 0)
  hp <- gl[gl$resource_group == "herbivores" & gl$consumer_group == "predators", ]
  expect_equal(hp$prop_consumers, 1)
  expect_error(group_links(azoxy_links[c("resource", "consumer")], g), "resource_community",
               class = "cosmet_error_input")
})
