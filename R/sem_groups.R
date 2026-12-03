# Trophic groups for structural equation models -------------------------------

# The six groups of Amador et al. (2024), in the order used in tables and plots.
sem_group_order <- c("phytoplankton", "microzooplankton", "macrozooplankton", "herbivores",
                     "detritivores", "predators")

diet_cols5 <- c("animal", "producer", "macrophyte", "microbe", "detritus")
diet_cols3 <- c("animal", "plant", "detritus")

#' Rules to assign taxa to groups
#'
#' Each rule says how [assign_groups()] gives a group to the taxa of one
#' community:
#' * `rule_community()`: every taxon of the community goes to one group (for
#'   example the whole phytoplankton);
#' * `rule_size()`: size classes, from a column of sizes (for example
#'   individual masses from 'bmassa');
#' * `rule_diet()`: the type of resource that makes the largest part of the
#'   diet (for example the diet profiles of 'bwebs');
#' * `rule_trait()`: the value of a column of the traits (for example the
#'   functional feeding group of each taxon from a trait database).
#'
#' `amador2024_rules()` gives the rules of the groups of Amador et al.
#' (2024).
#'
#' @param group Name of the group of every taxon of the community.
#' @param breaks Increasing sizes that separate the classes, in the unit of
#'   `size_col`. No default. A taxon smaller than the first break goes to the
#'   first class, one equal to a break or larger to the next.
#' @param labels With `rule_size()`, the names of the classes, one more than
#'   `breaks`. With `rule_diet()`, a character vector named `animal`, `plant`
#'   and `detritus`: the group of the taxa whose diet is mostly of that type
#'   (plants are producers and macrophytes; detritus includes microbes).
#' @param size_col Name of the column of sizes (default `"mass"`).
#' @param min_share Minimum share of the diet (0 to 1) in its main type for a
#'   taxon to be given that group. No default: with 0 every taxon goes to the
#'   type of its largest share; a higher value (for example 2/3, the share that
#'   'bwebs' calls dominant) leaves mixed diets to `mixed` or without a group.
#' @param mixed `NULL` (default: no group for mixed diets, to be given in
#'   `manual`) or the name of a group for the taxa whose largest share is below
#'   `min_share` or tied (for example `"omnivores"`).
#' @param column Name of the column of the traits with the group of each taxon.
#' @param size_threshold Size that separates the microzooplankton (smaller)
#'   from the macrozooplankton. No default: with the wet masses of
#'   [azoxy_traits] (mg), 0.005 separates the rotifers and nauplii from the
#'   cladocerans, copepods and ostracods, as in the article.
#'
#' @return An object of class `group_rule` (a list); `amador2024_rules()`
#'   returns a list of them named `phytoplankton`, `zooplankton` and
#'   `macroinvertebrates`.
#'
#' @references
#' Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
#' Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
#' fungicide azoxystrobin in two habitats representative of Mediterranean
#' coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267, 106828.
#' \doi{10.1016/j.aquatox.2023.106828}
#'
#' @seealso [assign_groups()].
#' @name group_rules
#' @examples
#' rule_size(breaks = c(0.005, 0.05), labels = c("small", "medium", "large"))
#' rule_diet(c(animal = "predators", plant = "grazers", detritus = "detritivores"),
#'           min_share = 0.5, mixed = "omnivores")
#' str(amador2024_rules(size_threshold = 0.005, min_share = 0))
NULL

#' @rdname group_rules
#' @export
rule_community <- function(group) {
  check_string(group)
  new_group_rule(list(by = "community", group = group))
}

#' @rdname group_rules
#' @export
rule_size <- function(breaks, labels, size_col = "mass") {
  if (missing(breaks)) {
    abort_input("`breaks` is missing and has no default: the sizes that separate the classes.")
  }
  if (missing(labels)) {
    abort_input("`labels` is missing: the names of the size classes, one more than `breaks`.")
  }
  if (!is.numeric(breaks) || length(breaks) == 0L || anyNA(breaks) ||
      any(!is.finite(breaks)) || any(breaks <= 0) || is.unsorted(breaks, strictly = TRUE)) {
    abort_input("`breaks` must be positive, finite and increasing sizes.")
  }
  check_labels(labels, length(breaks) + 1L, "labels")
  check_string(size_col)
  new_group_rule(list(by = "size", breaks = as.numeric(breaks), labels = labels,
                      size_col = size_col))
}

#' @rdname group_rules
#' @export
rule_diet <- function(labels, min_share, mixed = NULL) {
  if (missing(labels)) {
    abort_input(paste("`labels` is missing: the groups of the taxa that eat mostly animals,",
                      "plants and detritus, as c(animal = ..., plant = ..., detritus = ...)."))
  }
  if (!is.character(labels) || is.null(names(labels)) ||
      !setequal(names(labels), diet_cols3) || length(labels) != 3L) {
    abort_input("`labels` must be a character vector named `animal`, `plant` and `detritus`.")
  }
  check_labels(unname(labels), 3L, "labels")
  if (missing(min_share)) {
    abort_input(paste(
      "`min_share` is missing and has no default: the minimum share of the diet in its main",
      "type of resource (0 to give every taxon the type of its largest share)."))
  }
  check_number(min_share, lower = 0, upper = 1)
  check_string(mixed, allow_null = TRUE)
  new_group_rule(list(by = "diet", labels = labels[diet_cols3], min_share = min_share,
                      mixed = mixed))
}

#' @rdname group_rules
#' @export
rule_trait <- function(column) {
  check_string(column)
  new_group_rule(list(by = "trait", column = column))
}

#' @rdname group_rules
#' @export
amador2024_rules <- function(size_threshold, min_share) {
  if (missing(size_threshold)) {
    abort_input(paste(
      "`size_threshold` is missing and has no default: the size that separates the",
      "microzooplankton from the macrozooplankton (0.005 mg with the masses of azoxy_traits)."))
  }
  if (missing(min_share)) {
    abort_input(paste(
      "`min_share` is missing and has no default: the minimum share of the diet in its main",
      "type of resource (0 to give every taxon the type of its largest share)."))
  }
  list(
    phytoplankton = rule_community("phytoplankton"),
    zooplankton = rule_size(size_threshold, c("microzooplankton", "macrozooplankton")),
    macroinvertebrates = rule_diet(c(animal = "predators", plant = "herbivores",
                                     detritus = "detritivores"), min_share = min_share))
}

new_group_rule <- function(x) structure(x, class = "group_rule")

check_labels <- function(x, n, arg, call = sys.call(-1)) {
  if (!is.character(x) || length(x) != n || anyNA(x) || any(!nzchar(x)) || anyDuplicated(x)) {
    abort_input(sprintf("`%s` must be %d different, non-empty names.", arg, n), call = call)
  }
  invisible(x)
}

#' @export
print.group_rule <- function(x, ...) {
  txt <- switch(x$by,
    community = sprintf("every taxon -> %s", x$group),
    size = sprintf("size ('%s'): %s", x$size_col, paste(
      c(sprintf("< %s: %s", format(x$breaks[1]), x$labels[1]),
        sprintf(">= %s: %s", format(x$breaks), x$labels[-1])), collapse = "; ")),
    diet = sprintf("main type of diet (min_share = %s): %s%s", format(x$min_share),
                   paste(sprintf("%s -> %s", names(x$labels), x$labels), collapse = ", "),
                   if (is.null(x$mixed)) "" else paste0("; mixed -> ", x$mixed)),
    trait = sprintf("column '%s'", x$column))
  cat("<group_rule> ", txt, "\n", sep = "")
  invisible(x)
}

#' Groups of the taxa from rules by community
#'
#' `assign_groups()` puts each taxon in a group (for example a trophic or
#' functional group) with one rule per community: the whole community, size
#' classes, the main type of the diet or a column of traits (see
#' [group_rules]). The groups can then be added up by sample with
#' [group_totals()] and used in a structural equation model.
#' [amador2024_rules()] gives the six trophic groups of Amador et al. (2024):
#' phytoplankton, micro- and macrozooplankton (by size) and herbivorous,
#' detritivorous and predatory macroinvertebrates (by diet).
#'
#' @param traits A data frame with one row per taxon and the columns
#'   `community` and `taxon`, and those that the rules use: sizes for
#'   [rule_size()]; the diet for [rule_diet()], either the shares `animal`,
#'   `producer`, `macrophyte`, `microbe` and `detritus` of the diet profiles of
#'   'bwebs' or `animal`, `plant` and `detritus`; the column of
#'   [rule_trait()]. `NA` where unknown.
#' @param rules A list of rules ([group_rules]) named with the communities of
#'   `traits`, such as `amador2024_rules(size_threshold = 0.005, min_share =
#'   0)` for communities named `phytoplankton`, `zooplankton` and
#'   `macroinvertebrates`. No default. The taxa of a community without a rule
#'   get no group unless they are in `manual`.
#' @param manual `NULL` (default) or a data frame with the columns `taxon` and
#'   `group` (and `community` when a taxon name appears in more than one
#'   community): groups given by the user, which take precedence over the
#'   rules. Any group name is allowed.
#'
#' @return A data frame with the rows and the order of `traits` and the columns
#'   `community`, `taxon`, `group` (`NA` when no group could be given),
#'   `basis` (`"community"`, `"size"`, `"diet"`, `"trait"` or `"manual"`),
#'   `size`, the shares of the diet `animal`, `plant` (producers and
#'   macrophytes) and `detritus` (detritus and microbes), divided by their sum,
#'   `share` (the share of the main type), `status` (`"assigned"`,
#'   `"no_size"`, `"no_diet"`, `"mixed_diet"`, `"tied_diet"`, `"no_trait"` or
#'   `"other_community"`) and `reason`.
#'
#' @details
#' With [rule_diet()], two equal largest shares make a tied diet, and a
#' largest share below `min_share` a mixed one: both go to the group `mixed`
#' if the rule has one and get no group otherwise. The groups of Amador et
#' al. (2024) do not always follow their rules: the article counted *Hydra*
#' as microzooplankton and several predatory or detritivorous
#' macroinvertebrates as herbivores (see [amador2024_groups]).
#'
#' @references
#' Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
#' Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
#' fungicide azoxystrobin in two habitats representative of Mediterranean
#' coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267, 106828.
#' \doi{10.1016/j.aquatox.2023.106828}
#'
#' @seealso [group_rules], [group_totals()], [amador2024_groups],
#'   [azoxy_traits].
#' @export
#' @examples
#' g <- assign_groups(azoxy_traits, amador2024_rules(size_threshold = 0.005, min_share = 0),
#'                    manual = data.frame(community = "zooplankton", taxon = "Vorticella",
#'                                        group = "microzooplankton"))
#' table(g$group, g$basis)
#' # Taxa whose group differs from the one of the article
#' m <- merge(g, amador2024_groups, by = c("community", "taxon"),
#'            suffixes = c("", "_2024"))
#' m[m$group != m$group_2024, c("community", "taxon", "group", "group_2024", "share")]
#'
#' # Other rules: functional feeding groups from a column of the traits
#' head(multistress_traits)
#' rules <- list(phytoplankton = rule_community("phytoplankton"),
#'               zooplankton = rule_size(0.005, c("microzooplankton", "macrozooplankton")),
#'               macroinvertebrates = rule_trait("ffg"))
#' table(assign_groups(multistress_traits, rules)$group)
assign_groups <- function(traits, rules, manual = NULL) {
  check_data_frame(traits)
  check_columns(traits, c("community", "taxon"), arg = "traits")
  check_unique_key(traits, c("community", "taxon"), arg = "traits")
  if (missing(rules)) {
    abort_input(paste(
      "`rules` is missing and has no default: a list of rules named with the communities,",
      "such as amador2024_rules(size_threshold, min_share) or",
      "list(zooplankton = rule_size(...), macroinvertebrates = rule_trait(\"ffg\"))."))
  }
  if (inherits(rules, "group_rule") || !is.list(rules) ||
      !all(vapply(rules, inherits, logical(1), "group_rule"))) {
    abort_input(paste("`rules` must be a list of rules (rule_community(), rule_size(),",
                      "rule_diet() or rule_trait()) named with the communities."))
  }
  nm <- names(rules)
  if (length(rules) > 0L && (is.null(nm) || any(!nzchar(nm)) || anyDuplicated(nm))) {
    abort_input("`rules` must have one name per rule: the community it applies to.")
  }
  community <- as.character(traits$community)
  taxon <- as.character(traits$taxon)
  unknown <- setdiff(nm, community)
  if (length(unknown) > 0L && nrow(traits) > 0L) {
    abort_input(sprintf(
      "No taxon of `traits` has the community %s (a name of `rules`). Communities: %s.",
      format_items(quote_items(unknown)), format_items(quote_items(unique(community)))))
  }
  n <- nrow(traits)
  man <- manual_groups(manual, community, taxon)
  needs <- is.na(man)

  na_chr <- rep(NA_character_, n)
  na_num <- rep(NA_real_, n)
  out <- data.frame(community = community, taxon = taxon, group = na_chr,
                    basis = na_chr, size = na_num, animal = na_num,
                    plant = na_num, detritus = na_num, share = na_num,
                    status = rep("assigned", n), reason = na_chr,
                    stringsAsFactors = FALSE)
  shares <- NULL
  for (cm in nm) {
    r <- rules[[cm]]
    rows <- needs & community == cm
    if (!any(rows)) next
    if (r$by == "community") {
      out$group[rows] <- r$group
      out$basis[rows] <- "community"
    } else if (r$by == "size") {
      check_columns(traits, c(size_col = r$size_col), arg = "traits")
      check_numeric_column(traits, r$size_col, lower = 0, allow_na = TRUE, arg = "traits")
      s <- traits[[r$size_col]]
      out$size[rows] <- s[rows]
      ok <- rows & !is.na(s)
      cls <- findInterval(s[ok], r$breaks) + 1L
      out$group[ok] <- r$labels[cls]
      out$basis[ok] <- "size"
      no <- rows & is.na(s)
      out$status[no] <- "no_size"
      out$reason[no] <- sprintf("no size in '%s'", r$size_col)
    } else if (r$by == "diet") {
      if (is.null(shares)) shares <- diet_shares(traits)
      out$animal[rows] <- shares[rows, "animal"]
      out$plant[rows] <- shares[rows, "plant"]
      out$detritus[rows] <- shares[rows, "detritus"]
      for (i in which(rows)) {
        x <- shares[i, ]
        if (anyNA(x)) {
          out$status[i] <- "no_diet"
          out$reason[i] <- "no diet profile"
          next
        }
        top <- sort(x, decreasing = TRUE)
        out$share[i] <- top[[1]]
        tied <- abs(top[[1]] - top[[2]]) < 1e-12
        low <- top[[1]] < r$min_share
        why <- if (tied) {
          sprintf("equal largest shares (%s)", paste(names(top)[1:2], collapse = ", "))
        } else if (low) {
          sprintf("largest share %.2f (%s) below min_share = %s", top[[1]], names(top)[1],
                  format(r$min_share))
        } else {
          NA_character_
        }
        if (!tied && !low) {
          out$group[i] <- r$labels[[names(top)[1]]]
          out$basis[i] <- "diet"
        } else if (!is.null(r$mixed)) {
          out$group[i] <- r$mixed
          out$basis[i] <- "diet"
          out$reason[i] <- paste("mixed diet:", why)
        } else {
          out$status[i] <- if (tied) "tied_diet" else "mixed_diet"
          out$reason[i] <- why
        }
      }
    } else if (r$by == "trait") {
      check_columns(traits, c(column = r$column), arg = "traits")
      v <- traits[[r$column]]
      if (!is.character(v) && !is.factor(v)) {
        abort_input(sprintf("Column '%s' of `traits` must hold the names of the groups.",
                            r$column))
      }
      v <- as.character(v)
      ok <- rows & !is.na(v) & nzchar(v)
      out$group[ok] <- v[ok]
      out$basis[ok] <- "trait"
      no <- rows & !ok
      out$status[no] <- "no_trait"
      out$reason[no] <- sprintf("no value in '%s'", r$column)
    }
  }

  # Communities without a rule
  ot <- needs & !community %in% nm
  out$status[ot] <- "other_community"
  out$reason[ot] <- "no rule for the community"

  # Manual groups
  hm <- !is.na(man)
  out$group[hm] <- man[hm]
  out$basis[hm] <- "manual"
  out$status[hm] <- "assigned"
  out$reason[hm] <- NA_character_
  out
}

# Groups of `manual` for each row of traits (NA where not given).
manual_groups <- function(manual, community, taxon, call = sys.call(-1)) {
  out <- rep(NA_character_, length(taxon))
  if (is.null(manual)) {
    return(out)
  }
  check_data_frame(manual, call = call)
  check_columns(manual, c("taxon", "group"), arg = "manual", call = call)
  if (!is.character(manual$group) || anyNA(manual$group) || any(!nzchar(manual$group))) {
    abort_input("Column 'group' of `manual` must be non-empty text.", call = call)
  }
  if ("community" %in% names(manual)) {
    check_unique_key(manual, c("community", "taxon"), arg = "manual", call = call)
    k <- match(paste(community, taxon, sep = "\u001f"),
               paste(manual$community, manual$taxon, sep = "\u001f"))
  } else {
    check_unique_key(manual, "taxon", arg = "manual", call = call)
    shared <- unique(taxon[duplicated(taxon)])
    amb <- intersect(shared, manual$taxon)
    if (length(amb) > 0L) {
      abort_input(sprintf(
        paste("%s %s in more than one community: add a column 'community' to `manual`",
              "to say which one."),
        format_items(quote_items(amb)), if (length(amb) == 1L) "is" else "are"), call = call)
    }
    k <- match(taxon, manual$taxon)
  }
  out[!is.na(k)] <- manual$group[k[!is.na(k)]]
  out
}

# Shares of the diet grouped in animal, plant and detritus, divided by their sum.
diet_shares <- function(traits, call = sys.call(-1)) {
  if (all(diet_cols5 %in% names(traits))) {
    for (col in diet_cols5) {
      check_numeric_column(traits, col, lower = 0, allow_na = TRUE, arg = "traits", call = call)
    }
    m <- cbind(animal = traits$animal, plant = traits$producer + traits$macrophyte,
               detritus = traits$detritus + traits$microbe)
  } else if (all(diet_cols3 %in% names(traits))) {
    for (col in diet_cols3) {
      check_numeric_column(traits, col, lower = 0, allow_na = TRUE, arg = "traits", call = call)
    }
    m <- cbind(animal = traits$animal, plant = traits$plant, detritus = traits$detritus)
  } else {
    abort_input(sprintf(
      paste("`traits` needs the diets of the taxa with rule_diet(): the columns %s (diet",
            "profiles of 'bwebs') or %s."),
      format_items(quote_items(diet_cols5), max = Inf),
      format_items(quote_items(diet_cols3), max = Inf)), call = call)
  }
  tot <- rowSums(m)
  m[!is.na(tot) & tot <= 0, ] <- NA_real_
  m / ifelse(is.na(tot) | tot <= 0, NA_real_, tot)
}

#' Totals of trophic groups by sample
#'
#' `group_totals()` adds up the abundance or the biomass of the taxa of each
#' group in each sample (mesocosm and time), from one or several communities.
#' These totals are the variables of a structural equation model such as that
#' of Amador et al. (2024).
#'
#' @param x A [meso_data()] object, or a named list of them, one per community
#'   (for example `list(phytoplankton = ..., zooplankton = ...)`); the names
#'   are matched with the column `community` of `groups`.
#' @param groups A data frame with the columns `taxon` and `group` (and
#'   `community` when `x` is a list), such as [amador2024_groups] or the result
#'   of [assign_groups()]. Taxa with `NA` as group, or not in `groups`, are left
#'   out of the totals.
#' @param measure `"abundance"` or `"biomass"`. No default: Amador et al.
#'   (2024) used the total abundance; the biomass weighs each individual by its
#'   mass.
#' @param masses With `measure = "biomass"`: a data frame with the columns
#'   `taxon` and `mass` (and `community` when `x` is a list), the mass of an
#'   individual (or cell) of each taxon, such as the column `mass` of
#'   [azoxy_traits].
#' @param mass_unit With `measure = "biomass"`: the unit of `mass` (for
#'   example `"mg"`).
#' @param na_rm `FALSE` (default): a total is `NA` when a taxon of the group has
#'   an unknown value in the sample. `TRUE`: the sum of the known values, with
#'   the number of unknown ones in `n_missing`.
#'
#' @return A data frame (class `meso_group_totals`) with one row per community,
#'   group and sample, ordered by community, group, mesocosm and time, and the
#'   columns `community`, `group`, `mesocosm`, `time`, `treatment`,
#'   `concentration`, `value` (the total), `unit`, `n_taxa`, `n_missing` and
#'   `status` (`"complete"`, `"missing"` or `"partial"`). The attributes
#'   `measure` and `unassigned` (the taxa left out) go with it.
#'
#' @details
#' The biomass of a taxon in a sample is its value times its mass; the mass of
#' a taxon is the same in all samples and its uncertainty (for example the
#' prediction interval of 'bmassa') is not carried into the totals. A taxon
#' without a mass is an error only where it is present: absent, it weighs
#' nothing. The unit
#' of a biomass total is the unit of the mass over the basis of the abundance:
#' `"mg/L"` for individuals per litre and masses in mg.
#'
#' @seealso [assign_groups()], [sem_data()].
#' @export
#' @examples
#' zoo <- meso_data(subset(azoxy, community == "zooplankton"), mesocosm_col = "tank",
#'                  time_col = "day", treatment_col = "concentration",
#'                  concentration_col = "concentration", value_col = "abundance",
#'                  control = "0", zero_fill = FALSE, unit = "individuals/L")
#' tot <- group_totals(list(zooplankton = zoo), amador2024_groups, measure = "abundance")
#' head(tot)
#' # Biomass with the masses of bmassa; Vorticella has no mass and is left out
#' g <- amador2024_groups
#' g$group[g$taxon == "Vorticella"] <- NA
#' totb <- group_totals(list(zooplankton = zoo), g, measure = "biomass",
#'                      masses = azoxy_traits, mass_unit = "mg")
#' head(totb)
group_totals <- function(x, groups, measure, masses = NULL, mass_unit = NULL, na_rm = FALSE) {
  objs <- meso_list(x)
  check_data_frame(groups)
  check_columns(groups, c("taxon", "group"), arg = "groups")
  if (missing(measure)) {
    abort_input(paste(
      "`measure` is missing and has no default: \"abundance\" (the total number,",
      "as in Amador et al. 2024) or \"biomass\" (abundance times the mass of each taxon)."))
  }
  check_choice(measure, c("abundance", "biomass"))
  check_flag(na_rm)
  by_community <- !is.null(names(objs))
  if (by_community) {
    check_columns(groups, c("community", "taxon", "group"), arg = "groups")
    check_unique_key(groups, c("community", "taxon"), arg = "groups")
    unknown <- setdiff(names(objs), groups$community)
    if (length(unknown) > 0L) {
      abort_input(sprintf(
        "No row of `groups` has the community %s (the names of `x`).",
        format_items(quote_items(unknown))))
    }
  } else {
    check_unique_key(groups, "taxon", arg = "groups")
  }
  if (measure == "biomass") {
    if (is.null(masses)) {
      abort_input(paste("`measure = \"biomass\"` needs `masses`: the mass of an individual",
                        "of each taxon."))
    }
    check_data_frame(masses)
    check_columns(masses, c(if (by_community) "community", "taxon", "mass"), arg = "masses")
    check_numeric_column(masses, "mass", lower = 0, allow_na = TRUE, arg = "masses")
    if (is.null(mass_unit)) {
      abort_input(paste("`measure = \"biomass\"` needs `mass_unit`, the unit of the masses",
                        "(e.g. \"mg\")."))
    }
    check_string(mass_unit)
  }

  pieces <- list()
  unassigned <- list()
  for (i in seq_along(objs)) {
    d <- objs[[i]]$data
    comm <- if (by_community) names(objs)[i] else NA_character_
    key_g <- if (by_community) {
      paste(groups$community, groups$taxon, sep = "\u001f")
    } else {
      groups$taxon
    }
    key_d <- if (by_community) paste(comm, d$taxon, sep = "\u001f") else d$taxon
    grp <- groups$group[match(key_d, key_g)]
    left <- unique(d$taxon[is.na(grp)])
    if (length(left) > 0L) {
      unassigned[[length(unassigned) + 1L]] <- data.frame(community = comm, taxon = sort(left),
                                                         stringsAsFactors = FALSE)
    }
    v <- d$value
    unit <- objs[[i]]$settings$unit
    if (measure == "biomass") {
      key_m <- if (by_community) {
        paste(masses$community, masses$taxon, sep = "\u001f")
      } else {
        masses$taxon
      }
      if (anyDuplicated(key_m)) {
        abort_input("`masses` has more than one row for a taxon.")
      }
      m <- masses$mass[match(key_d, key_m)]
      no_mass <- unique(d$taxon[!is.na(grp) & is.na(m) & !is.na(v) & v > 0])
      if (length(no_mass) > 0L) {
        abort_input(sprintf(
          paste("No mass for %s%s, which %s present in some samples. Give their mass in",
                "`masses`, or leave them out of the groups (group NA)."),
          format_items(quote_items(no_mass)),
          if (by_community) paste0(" (community '", comm, "')") else "",
          if (length(no_mass) == 1L) "is" else "are"))
      }
      # an absent taxon weighs nothing, whatever its mass
      v <- ifelse(!is.na(v) & v == 0, 0, v * m)
      unit <- biomass_unit(unit, mass_unit)
    }
    keep <- !is.na(grp)
    if (!any(keep)) next
    dk <- d[keep, ]
    dk$group <- grp[keep]
    dk$v <- v[keep]
    key <- paste(dk$group, dk$mesocosm, format_time_key(dk$time), sep = "\u001f")
    first <- !duplicated(key)
    tot <- dk[first, c("group", "mesocosm", "time", "treatment", "concentration")]
    f <- factor(key, levels = key[first])
    tot$value <- as.vector(tapply(dk$v, f, sum, na.rm = TRUE))
    tot$n_taxa <- as.vector(tapply(dk$v, f, length))
    tot$n_missing <- as.vector(tapply(is.na(dk$v), f, sum))
    tot$status <- ifelse(tot$n_missing == 0L, "complete", if (na_rm) "partial" else "missing")
    if (!na_rm) tot$value[tot$n_missing > 0L] <- NA_real_
    tot$value[tot$n_missing == tot$n_taxa] <- NA_real_
    tot$status[tot$n_missing == tot$n_taxa] <- "missing"
    tot$community <- comm
    tot$unit <- if (is.null(unit)) NA_character_ else unit
    pieces[[length(pieces) + 1L]] <- tot
  }
  if (length(pieces) == 0L) {
    abort_input("No taxon of `x` has a group in `groups`.")
  }
  out <- do.call(rbind, pieces)
  out <- out[order(out$community, group_rank(out$group), out$group, out$mesocosm, out$time,
                   method = "radix"),
             c("community", "group", "mesocosm", "time", "treatment", "concentration", "value",
               "unit", "n_taxa", "n_missing", "status")]
  rownames(out) <- NULL
  dup <- unique(out$group[duplicated(out[c("group", "mesocosm", "time")])])
  if (length(dup) > 0L) {
    abort_input(sprintf(
      "Group %s has taxa in more than one community: give each group the taxa of one community.",
      format_items(quote_items(dup))))
  }
  un <- if (length(unassigned)) do.call(rbind, unassigned) else
    data.frame(community = character(), taxon = character())
  if (nrow(un) > 0L) {
    shown <- if (by_community) paste0(un$taxon, " (", un$community, ")") else un$taxon
    warning(warningCondition(sprintf(
      "%d %s without a group %s left out of the totals: %s.",
      nrow(un), if (nrow(un) == 1L) "taxon" else "taxa", if (nrow(un) == 1L) "is" else "are",
      format_items(shown)), class = "cosmet_warning_unassigned"))
  }
  attr(out, "measure") <- measure
  attr(out, "unassigned") <- un
  class(out) <- c("meso_group_totals", "data.frame")
  out
}

# A meso_data object or a list of them; names kept (NULL for a single object).
meso_list <- function(x, arg = "x", call = sys.call(-1)) {
  if (inherits(x, "meso_data")) {
    return(list(x))
  }
  if (!is.list(x) || length(x) == 0L || !all(vapply(x, inherits, logical(1), "meso_data"))) {
    abort_input(sprintf("`%s` must be a meso_data object or a named list of them.", arg),
                call = call)
  }
  nm <- names(x)
  if (is.null(nm) || any(!nzchar(nm)) || anyNA(nm) || anyDuplicated(nm)) {
    abort_input(sprintf(
      "The list `%s` must have a different name for each element (its community).", arg),
      call = call)
  }
  x
}

# Unit of a biomass total: "mg/L" for "individuals/L" and "mg".
biomass_unit <- function(unit, mass_unit) {
  if (is.null(unit) || is.na(unit)) {
    return(mass_unit)
  }
  basis <- sub("^\\s*(cells?|individuals?|ind\\.?|counts?)\\s*/\\s*", "", unit)
  if (!identical(basis, unit)) paste0(mass_unit, "/", basis) else paste(mass_unit, "x", unit)
}

# Order of the groups: those of Amador et al. (2024) first, then the others.
group_rank <- function(g) {
  r <- match(g, sem_group_order)
  r[is.na(r)] <- length(sem_group_order) + 1L
  r
}

#' Trophic links between groups
#'
#' `group_links()` summarises a food web among taxa (such as the potential
#' links of the metaweb of 'bwebs', [azoxy_links]) as links between the
#' trophic groups of the taxa. [sem_model()] uses them for a model whose
#' paths follow the food web.
#'
#' @param links A data frame with one row per trophic link and the columns
#'   `resource` and `consumer` (taxa), and `resource_community` and
#'   `consumer_community` when `groups` has a column `community`.
#' @param groups A data frame with the columns `taxon` and `group` (and
#'   `community`), such as the result of [assign_groups()].
#'
#' @return A data frame with one row per pair of groups with at least one
#'   link, ordered by consumer and resource group, and the columns
#'   `resource_group`, `consumer_group`, `n_links` (links between their taxa),
#'   `n_consumers` (taxa of the consumer group that eat at least one taxon of
#'   the resource group), `consumers_in_group` (taxa of the consumer group in
#'   `groups`), `prop_consumers`, `n_resources`, `resources_in_group`,
#'   `prop_resources` and `within` (`TRUE` for links inside a group).
#'   Links of taxa without a group are left out (attribute `unassigned`).
#'
#' @details
#' A food web of potential links connects almost every pair of groups. The
#' proportions help to keep only the links that characterise a group: for
#' example, links that at least half of the taxa of the consumer group have
#' (`prop_consumers >= 0.5`). That choice is part of the hypothesis of the
#' model and is left to the user.
#'
#' @seealso [sem_model()], [azoxy_links].
#' @export
#' @examples
#' g <- assign_groups(azoxy_traits, amador2024_rules(size_threshold = 0.005, min_share = 0),
#'                    manual = data.frame(community = "zooplankton", taxon = "Vorticella",
#'                                        group = "microzooplankton"))
#' gl <- group_links(azoxy_links, g)
#' gl[gl$prop_consumers >= 0.5 & !gl$within, ]
group_links <- function(links, groups) {
  check_data_frame(links)
  check_data_frame(groups)
  check_columns(links, c("resource", "consumer"), arg = "links")
  check_columns(groups, c("taxon", "group"), arg = "groups")
  by_community <- "community" %in% names(groups)
  if (by_community) {
    check_columns(links, c("resource_community", "consumer_community"), arg = "links")
    check_unique_key(groups, c("community", "taxon"), arg = "groups")
    kg <- paste(groups$community, groups$taxon, sep = "\u001f")
    kr <- paste(links$resource_community, links$resource, sep = "\u001f")
    kc <- paste(links$consumer_community, links$consumer, sep = "\u001f")
  } else {
    check_unique_key(groups, "taxon", arg = "groups")
    kg <- groups$taxon
    kr <- links$resource
    kc <- links$consumer
  }
  gr <- groups$group[match(kr, kg)]
  gc <- groups$group[match(kc, kg)]
  ok <- !is.na(gr) & !is.na(gc)
  un <- unique(c(kr[is.na(gr)], kc[is.na(gc)]))
  if (!any(ok)) {
    abort_input("No link of `links` joins two taxa with a group in `groups`.")
  }
  l <- data.frame(rg = gr[ok], cg = gc[ok], r = kr[ok], c = kc[ok], stringsAsFactors = FALSE)
  l <- unique(l)
  size <- table(groups$group[!is.na(groups$group)])
  key <- paste(l$rg, l$cg, sep = "\u001f")
  pairs <- unique(l[c("rg", "cg")])
  kp <- paste(pairs$rg, pairs$cg, sep = "\u001f")
  out <- data.frame(
    resource_group = pairs$rg, consumer_group = pairs$cg,
    n_links = as.vector(table(factor(key, levels = kp))),
    n_consumers = vapply(kp, function(k) length(unique(l$c[key == k])), integer(1)),
    consumers_in_group = as.vector(size[pairs$cg]),
    n_resources = vapply(kp, function(k) length(unique(l$r[key == k])), integer(1)),
    resources_in_group = as.vector(size[pairs$rg]),
    stringsAsFactors = FALSE)
  out$prop_consumers <- out$n_consumers / out$consumers_in_group
  out$prop_resources <- out$n_resources / out$resources_in_group
  out$within <- out$resource_group == out$consumer_group
  out <- out[order(group_rank(out$consumer_group), out$consumer_group,
                   group_rank(out$resource_group), out$resource_group, method = "radix"),
             c("resource_group", "consumer_group", "n_links", "n_consumers",
               "consumers_in_group", "prop_consumers", "n_resources", "resources_in_group",
               "prop_resources", "within")]
  rownames(out) <- NULL
  attr(out, "unassigned") <- un
  out
}
