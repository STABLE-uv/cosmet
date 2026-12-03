# Data of a structural equation model -----------------------------------------

#' Table of a structural equation model
#'
#' `sem_data()` puts together the variables of a structural equation model
#' (SEM) of a mesocosm experiment in a table with one row per sample
#' (mesocosm and time): the totals of the groups, other measured variables
#' (such as functional endpoints), the stressors and other covariates. It
#' handles one stressor or several (for example an insecticide and three
#' temperature regimes in a factorial design), their interactions, values of
#' earlier samples (lags) and a grouping for multigroup models. The responses
#' can be transformed with \eqn{\ln(A x + 1)}.
#'
#' @param responses The response variables: the result of [group_totals()], a
#'   [meso_data()] object (each taxon or variable becomes a response; its
#'   `value` is used, not `response`), or a list of them. The names of the
#'   variables must be syntactically valid names (see [make.names()]) and
#'   unique.
#' @param exposure The stressors. `NULL` (default): the nominal concentration
#'   of the design (column `concentration`, which the sources must have). Or a
#'   table of their values (see *Tables*) with one column per stressor: for
#'   example the concentration of an insecticide and the temperature regime of
#'   each treatment, or the time-weighted average concentrations of
#'   [calc_twa()] of each mesocosm.
#' @param covariates `NULL` (default) or a table (see *Tables*) of other
#'   variables that affect the responses, such as the habitat.
#' @param interactions The products of stressors to add as variables. No
#'   default when `exposure` has two or more stressors (with one, none): `FALSE`
#'   (none: the effects of the stressors add up on the scale of the data),
#'   `TRUE` (the product of each pair of stressors), or a list of character
#'   vectors, each with the names of two or more columns of `exposure` or
#'   `covariates` whose interaction is wanted (with the products of all their
#'   subsets, as `a * b * c` in a formula).
#' @param lags `NULL` (default) or the values of earlier samples of the same
#'   mesocosm to add as variables: one positive whole number (every response,
#'   that many samples back), or a named list or vector (names: responses or
#'   variables of tables by time; values: lags). The variable `x` of the
#'   previous sample is `x_lag1`.
#' @param by `NULL` (default) or a table (see *Tables*) with one column whose
#'   values split the samples into groups (for example habitats or periods of
#'   the experiment) for a multigroup fit (`group` in [fit_sem()]). It is not
#'   a variable of the model.
#' @param times `NULL` (default: all the times) or the sampling times to keep.
#' @param A `NULL` (default: no transformation) or the factor of
#'   \eqn{\ln(A x + 1)}: one positive number for all the responses, or a named
#'   vector with one value per response (`NA`: not transformed). Amador et al.
#'   (2024) used \eqn{\ln(x + 1)}, that is `A = 1`.
#'
#' @return An object of class `meso_sem_data`, a list with
#'   * `data`: one row per sample present in all the sources, ordered by
#'     mesocosm and time, with `mesocosm`, `time`, `treatment`,
#'     `concentration`, the column of `by`, and the variables;
#'   * `variables`: one row per variable, with its `role` (`"exposure"`,
#'     `"interaction"`, `"covariate"` or `"response"`), `source` (`"groups"`,
#'     `"meso_data"`, `"design"`, `"table"`, `"indicator"`, `"product"` or
#'     `"lag"`), `unit` (of the original values), `A`, `transform`, `of` (the
#'     column of an indicator, the variables of a product joined by `":"`, or
#'     the variable of a lag), `level` (of an indicator) and `lag`;
#'   * `settings`: the times, the transformation, the stressors and
#'     covariates as given (`terms`), the levels of the categorical ones
#'     (`factors`) and the name of the column of `by`;
#'   * `diagnostics`: the samples left out because a source lacks them
#'     (`dropped`) and the number of rows with unknown values.
#'
#' @section Tables:
#' `exposure`, `covariates` and `by` are data frames whose rows are found by
#' one of these keys: `treatment` (one row per treatment of the design),
#' `mesocosm`, `mesocosm` and `time` (one row per sample), or `time` (one row
#' per sampling time). The other columns are the variables. Numbers stay as
#' they are and `TRUE`/`FALSE` become 1 and 0. A column of text or a factor is
#' categorical: each level but the first becomes an indicator variable (0 or
#' 1) named `column_level` (`temperature_heatwave`), so the first level (the
#' first value of the column, or the first level of a factor) is the
#' reference, for example the ambient temperature.
#'
#' @section Interactions:
#' A product of two stressors is a variable of its own: its effect is what the
#' combination adds to the sum of their separate effects, on the scale of the
#' data. With \eqn{\ln(A x + 1)}, effects that add up on that scale multiply
#' on the scale of the counts, so the product measures the departure from
#' multiplicative effects rather than from additive ones (Schäfer and Piggott
#' 2018). The products are of the values as given (an indicator times a
#' concentration is the concentration where the indicator is 1); a
#' categorical stressor gives one product per indicator. [sem_scenarios()]
#' gives the effect of each combination of stressors.
#'
#' @section Lags:
#' The value of a lag is that of the earlier sample of the same mesocosm in
#' the order of the sampling times, before `times` keeps some of them; it is
#' `NA` for the first samples and where the earlier sample is not in every
#' source. A lag of a response is a response too (the stressors can affect
#' it) and is transformed as its variable. [sem_model()] uses lags for paths
#' along the food web with a delay.
#'
#' @section Missing values and zeros:
#' A sample is kept only if every source has it; an unknown value (`NA`) stays
#' `NA` and [fit_sem()] leaves that row out. Zeros are zeros: with `A`, they
#' become 0.
#'
#' @references
#' Schäfer RB, Piggott JJ (2018). Advancing understanding and prediction in
#' multiple stressor research through a mechanistic basis for null models.
#' *Global Change Biology* 24, 1817–1826. \doi{10.1111/gcb.14073}
#'
#' @seealso [group_totals()], [sem_model()], [fit_sem()], [sem_scenarios()].
#' @export
#' @examples
#' communities <- lapply(c(phytoplankton = "phytoplankton", zooplankton = "zooplankton",
#'                         macroinvertebrates = "macroinvertebrates"), function(cm) {
#'   meso_data(subset(azoxy, community == cm), mesocosm_col = "tank", time_col = "day",
#'             treatment_col = "concentration", concentration_col = "concentration",
#'             value_col = "abundance", control = "0", zero_fill = FALSE)
#' })
#' totals <- group_totals(communities, amador2024_groups, measure = "abundance")
#' functions <- meso_data(azoxy_functions, mesocosm_col = "tank", time_col = "day",
#'                        treatment_col = "concentration",
#'                        concentration_col = "concentration", taxon_col = "endpoint",
#'                        control = "0", zero_fill = FALSE)
#' lake <- unique(data.frame(mesocosm = azoxy$tank,
#'                           lake = as.numeric(azoxy$habitat == "eutrophic_lake")))
#' sd <- sem_data(list(totals, functions), covariates = lake, times = c(7, 21), A = 1)
#' sd
#'
#' # Two stressors in a factorial design, one of them with three levels
#' zoo <- meso_data(subset(multistress, community == "zooplankton"),
#'                  treatment_col = "treatment", control = "C", zero_fill = FALSE)
#' stressors <- unique(multistress[c("treatment", "insecticide", "temperature")])
#' stressors
#' sd2 <- sem_data(zoo, exposure = stressors, interactions = TRUE, times = 21, A = 1)
#' sd2$variables[sd2$variables$role != "response", ]
sem_data <- function(responses, exposure = NULL, covariates = NULL, interactions, lags = NULL,
                     by = NULL, times = NULL, A = NULL) {
  sources <- sem_sources(responses)
  long <- do.call(rbind, lapply(sources, `[[`, "long"))
  info <- do.call(rbind, lapply(sources, `[[`, "info"))
  dup <- unique(info$variable[duplicated(info$variable)])
  if (length(dup) > 0L) {
    abort_input(sprintf(
      "The variable %s comes from more than one source: give each variable once.",
      format_items(quote_items(dup))))
  }
  bad <- info$variable[make.names(info$variable) != info$variable]
  if (length(bad) > 0L) {
    abort_input(sprintf(
      paste("%s %s not a syntactically valid name for a model (see make.names()). Rename",
            "the groups or variables (for example \"%s\")."),
      format_items(quote_items(bad)), if (length(bad) == 1L) "is" else "are",
      make.names(bad[1])))
  }
  reserved <- c("mesocosm", "time", "treatment", "concentration")
  clash <- intersect(info$variable, reserved)
  if (length(clash) > 0L) {
    abort_input(sprintf("%s cannot be the name of a response (it is a column of the table).",
                        format_items(quote_items(clash))))
  }

  # Design: one treatment and concentration per mesocosm in all the sources
  des <- unique(long[c("mesocosm", "treatment", "concentration")])
  if (anyDuplicated(des$mesocosm)) {
    m <- unique(des$mesocosm[duplicated(des$mesocosm)])
    abort_input(sprintf(
      "Mesocosm %s has different treatments or concentrations in different sources.",
      format_items(quote_items(m))))
  }

  # Samples present in all the sources
  skey <- function(m, t) paste(m, format_time_key(t), sep = "\u001f")
  samples <- lapply(sources, function(s) unique(skey(s$long$mesocosm, s$long$time)))
  all_keys <- unique(unlist(samples))
  in_all <- Reduce(intersect, samples)
  dropped_keys <- setdiff(all_keys, in_all)
  first <- long[!duplicated(skey(long$mesocosm, long$time)), c("mesocosm", "time")]
  first <- first[order(first$mesocosm, first$time, method = "radix"), ]
  dropped <- first[skey(first$mesocosm, first$time) %in% dropped_keys, ]
  rownames(dropped) <- NULL
  if (!is.null(times)) {
    if (!is.numeric(times) || length(times) == 0L || anyNA(times)) {
      abort_input("`times` must be a numeric vector of sampling times.")
    }
    absent <- times[!format_time_key(times) %in% format_time_key(first$time)]
    if (length(absent) > 0L) {
      abort_input(sprintf("No sample at time %s.", format_items(absent)))
    }
  }
  wide <- first[skey(first$mesocosm, first$time) %in% in_all, ]
  if (nrow(wide) == 0L) {
    abort_input("No sample is present in all the sources.")
  }
  k <- match(wide$mesocosm, des$mesocosm)
  wide$treatment <- des$treatment[k]
  wide$concentration <- des$concentration[k]
  wkey <- skey(wide$mesocosm, wide$time)
  for (v in info$variable) {
    lv <- long[long$variable == v, ]
    wide[[v]] <- lv$value[match(wkey, skey(lv$mesocosm, lv$time))]
  }

  # Transformation of the responses
  info$A <- sem_transform_factors(A, info$variable)
  for (i in seq_len(nrow(info))) {
    a <- info$A[i]
    if (is.na(a)) next
    x <- wide[[info$variable[i]]]
    if (any(x < 0, na.rm = TRUE)) {
      abort_input(sprintf("ln(A x + 1) needs non-negative values; '%s' has negative values.",
                          info$variable[i]))
    }
    wide[[info$variable[i]]] <- log1p(a * x)
  }
  info$transform <- ifelse(is.na(info$A), "none",
                           ifelse(info$A == 1, "ln(x + 1)",
                                  sprintf("ln(%s x + 1)",
                                          vapply(info$A, format, character(1)))))
  info$role <- "response"
  info <- sem_info(info)
  varying <- info$variable
  used <- c(reserved, info$variable)

  # Stressors
  terms <- data.frame(name = character(), role = character(), type = character(),
                      stringsAsFactors = FALSE)
  factors <- list()
  if (is.null(exposure)) {
    if (anyNA(wide$concentration)) {
      abort_input(paste(
        "The sources have no nominal concentration (`concentration_col` of meso_data()):",
        "give the stressors as a table in `exposure`."))
    }
    ex_info <- sem_info(data.frame(variable = "concentration", source = "design",
                                   unit = NA_character_, A = NA_real_, transform = "none",
                                   role = "exposure", stringsAsFactors = FALSE))
    terms <- data.frame(name = "concentration", role = "exposure", type = "numeric",
                        stringsAsFactors = FALSE)
  } else {
    ex <- sem_table(wide, exposure, "exposure", used)
    wide <- ex$wide
    ex_info <- ex$info
    ex_info$role <- "exposure"
    terms <- ex$terms
    terms$role <- "exposure"
    factors <- ex$factors
    if (ex$varying) varying <- c(varying, ex_info$variable)
  }
  used <- c(used, ex_info$variable, terms$name)
  cov_info <- NULL
  if (!is.null(covariates)) {
    cv <- sem_table(wide, covariates, "covariates", used)
    wide <- cv$wide
    cov_info <- cv$info
    cov_info$role <- "covariate"
    cv$terms$role <- "covariate"
    terms <- rbind(terms, cv$terms)
    factors <- c(factors, cv$factors)
    if (cv$varying) varying <- c(varying, cov_info$variable)
    used <- c(used, cov_info$variable, cv$terms$name)
  }

  # Interactions
  n_stressors <- sum(terms$role == "exposure")
  if (missing(interactions)) {
    if (n_stressors >= 2L) {
      abort_input(paste(
        "`interactions` is missing and has no default with two or more stressors: FALSE",
        "(effects that add up on the scale of the data), TRUE (the product of each pair of",
        "stressors) or a list of the stressors whose interaction is wanted, such as",
        sprintf("list(c(\"%s\", \"%s\")).", terms$name[1], terms$name[2])))
    }
    interactions <- FALSE
  }
  prod <- sem_products(wide, interactions, terms, factors, used)
  wide <- prod$wide
  int_info <- prod$info
  used <- c(used, int_info$variable)

  # Grouping for multigroup fits
  by_name <- NULL
  by_levels <- NULL
  if (!is.null(by)) {
    bt <- sem_table(wide, by, "by", used, raw = TRUE)
    if (length(bt$columns) != 1L) {
      abort_input(sprintf("`by` must have one column besides its keys; it has %d.",
                          length(bt$columns)))
    }
    by_name <- bt$columns
    wide <- bt$wide
    bv <- by[[by_name]]
    by_levels <- if (is.factor(bv)) levels(droplevels(bv)) else unique(as.character(bv))
    if (anyNA(wide[[by_name]])) {
      abort_input(sprintf("Column '%s' of `by` has missing values in some samples.", by_name))
    }
    used <- c(used, by_name)
  }

  # Lags (on all the samples of each mesocosm, before `times`)
  all_info <- rbind(ex_info, int_info, cov_info, info)
  lag_info <- NULL
  if (!is.null(lags)) {
    spec <- sem_lag_spec(lags, info$variable)
    not_varying <- setdiff(spec$variable, varying)
    if (length(not_varying) > 0L) {
      abort_input(sprintf(
        paste("%s %s not a response or a variable of a table by time: a lag needs a",
              "variable that changes between samples."),
        format_items(quote_items(not_varying)), if (length(not_varying) == 1L) "is" else "are"))
    }
    pos <- match(wkey, skey(first$mesocosm, first$time))
    idx_first <- stats::ave(seq_len(nrow(first)), first$mesocosm, FUN = seq_along)
    lag_rows <- list()
    for (i in seq_len(nrow(spec))) {
      v <- spec$variable[i]
      l <- spec$lag[i]
      name <- paste0(v, "_lag", l)
      if (name %in% used) {
        abort_input(sprintf("The lag '%s' has the name of another variable or column.", name))
      }
      full <- rep(NA_real_, nrow(first))
      full[pos] <- wide[[v]]
      src <- pos - l
      ok <- idx_first[pos] > l
      val <- rep(NA_real_, nrow(wide))
      val[ok] <- full[src[ok]]
      wide[[name]] <- val
      base <- all_info[all_info$variable == v, ]
      base$variable <- name
      base$source <- "lag"
      base$of <- v
      base$level <- NA_character_
      base$lag <- l
      lag_rows[[i]] <- base
      used <- c(used, name)
    }
    lag_info <- do.call(rbind, lag_rows)
  }

  # Times kept
  if (!is.null(times)) {
    wide <- wide[format_time_key(wide$time) %in% format_time_key(times), ]
    if (nrow(wide) == 0L) {
      abort_input("No sample is present in all the sources at the times given.")
    }
  }
  variables <- rbind(all_info, lag_info)
  variables <- variables[c("variable", "role", "source", "unit", "A", "transform", "of", "level",
                           "lag")]
  rownames(variables) <- NULL
  exo <- variables$variable[variables$role != "response"]
  const <- exo[vapply(exo, function(v) {
    x <- wide[[v]][!is.na(wide[[v]])]
    length(unique(x)) < 2L
  }, logical(1))]
  if (length(const) > 0L) {
    abort_input(sprintf(
      paste("%s %s the same value in every sample: %s cannot be in a model. A product of",
            "stressors is constant when the design has no samples with the combination."),
      format_items(quote_items(const)), if (length(const) == 1L) "has" else "have",
      if (length(const) == 1L) "it" else "they"))
  }
  rownames(wide) <- NULL
  cols <- c("mesocosm", "time", "treatment", "concentration", by_name,
            setdiff(variables$variable, "concentration"))
  wide <- wide[cols]
  structure(list(
    data = wide,
    variables = variables,
    settings = list(times = sort(unique(wide$time)), A = A,
                    exposure = variables$variable[variables$role == "exposure"],
                    terms = terms, factors = factors, by = by_name, by_levels = by_levels),
    diagnostics = list(dropped = dropped,
                       n_incomplete = sum(!stats::complete.cases(wide[variables$variable])))
  ), class = "meso_sem_data")
}

# Information table with the columns of indicators, products and lags.
sem_info <- function(info) {
  if (is.null(info$of)) info$of <- rep(NA_character_, nrow(info))
  if (is.null(info$level)) info$level <- rep(NA_character_, nrow(info))
  if (is.null(info$lag)) info$lag <- rep(NA_integer_, nrow(info))
  info[c("variable", "role", "source", "unit", "A", "transform", "of", "level", "lag")]
}

# Long tables (mesocosm, time, treatment, concentration, variable, value) and
# variable information of each source of responses.
sem_sources <- function(responses, call = sys.call(-1)) {
  one <- inherits(responses, "meso_group_totals") || inherits(responses, "meso_data")
  if (one) responses <- list(responses)
  ok <- is.list(responses) && length(responses) > 0L &&
    all(vapply(responses, function(r) inherits(r, "meso_group_totals") ||
                 inherits(r, "meso_data"), logical(1)))
  if (!ok) {
    abort_input(paste(
      "`responses` must be the result of group_totals(), a meso_data object or a list of",
      "them."), call = call)
  }
  n_rows <- vapply(responses, function(r) {
    if (inherits(r, "meso_group_totals")) nrow(r) else nrow(r$data)
  }, integer(1))
  if (any(n_rows == 0L)) {
    empty <- which(n_rows == 0L)
    where <- if (length(responses) == 1L) {
      ""
    } else {
      nm <- names(responses)
      sprintf(" in %s %s", if (length(empty) == 1L) "element" else "elements",
              format_items(if (is.null(nm)) empty else quote_items(nm[empty]), max = Inf))
    }
    abort_input(sprintf(
      "`responses` has no rows%s: a model needs at least one sample of each variable.",
      where), call = call)
  }
  lapply(responses, function(r) {
    if (inherits(r, "meso_group_totals")) {
      long <- data.frame(mesocosm = r$mesocosm, time = r$time, treatment = r$treatment,
                         concentration = r$concentration, variable = r$group,
                         value = r$value, stringsAsFactors = FALSE)
      u <- unique(r[c("group", "unit")])
      info <- data.frame(variable = u$group, source = "groups", unit = u$unit,
                         stringsAsFactors = FALSE)
    } else {
      d <- r$data
      long <- data.frame(mesocosm = d$mesocosm, time = d$time, treatment = d$treatment,
                         concentration = d$concentration, variable = d$taxon,
                         value = d$value, stringsAsFactors = FALSE)
      u <- r$settings$unit
      info <- data.frame(variable = unique(d$taxon), source = "meso_data",
                         unit = if (is.null(u)) NA_character_ else u,
                         stringsAsFactors = FALSE)
    }
    list(long = long, info = info)
  })
}

# Factors A of ln(A x + 1) for each variable (NA: not transformed).
sem_transform_factors <- function(A, variables, call = sys.call(-1)) {
  if (is.null(A)) {
    return(rep(NA_real_, length(variables)))
  }
  if (!is.numeric(A) || length(A) == 0L) {
    abort_input("`A` must be NULL, a positive number or a named numeric vector.", call = call)
  }
  if (is.null(names(A))) {
    if (length(A) != 1L || is.na(A) || A <= 0) {
      abort_input("Without names, `A` must be a single positive number.", call = call)
    }
    return(rep(unname(A), length(variables)))
  }
  missing_v <- setdiff(variables, names(A))
  extra <- setdiff(names(A), variables)
  if (length(missing_v) > 0L || length(extra) > 0L) {
    abort_input(sprintf(
      "The names of `A` must be the responses (use NA for no transformation).%s%s",
      if (length(missing_v)) paste0(" Missing: ", format_items(missing_v), ".") else "",
      if (length(extra)) paste0(" Unknown: ", format_items(extra), ".") else ""), call = call)
  }
  a <- unname(A[variables])
  if (any(!is.na(a) & a <= 0)) {
    abort_input("The factors of `A` must be positive (or NA).", call = call)
  }
  a
}

# Join a table to the wide data by treatment, mesocosm, mesocosm and time, or
# time. Numbers stay, logicals become 0/1 and text or factors become
# indicators of their levels but the first (or stay as text with raw = TRUE).
# Returns the wide data, the variable information, the terms (columns as
# given) with their type, the levels of the categorical ones and whether the
# values change between the samples of a mesocosm.
sem_table <- function(wide, tab, arg, reserved, raw = FALSE, call = sys.call(-1)) {
  check_data_frame(tab, arg = arg, call = call)
  nms <- names(tab)
  if ("treatment" %in% nms && any(c("mesocosm", "time") %in% nms)) {
    abort_input(sprintf(
      "`%s` must give its values by treatment, or by mesocosm and/or time, not both.", arg),
      call = call)
  }
  key <- if ("treatment" %in% nms) {
    "treatment"
  } else {
    intersect(c("mesocosm", "time"), nms)
  }
  if (length(key) == 0L) {
    abort_input(sprintf(
      "`%s` needs a column 'treatment', 'mesocosm' or 'time' to find its rows.", arg),
      call = call)
  }
  check_unique_key(tab, key, arg = arg, call = call)
  cols <- setdiff(nms, key)
  if (length(cols) == 0L) {
    abort_input(sprintf("`%s` has no column besides %s.", arg,
                        format_items(quote_items(key), max = Inf)), call = call)
  }
  clash <- intersect(cols, reserved)
  if (length(clash) > 0L) {
    abort_input(sprintf("Column %s of `%s` has the name of another variable or column.",
                        format_items(quote_items(clash)), arg), call = call)
  }
  bad <- cols[make.names(cols) != cols]
  if (length(bad) > 0L) {
    abort_input(sprintf("Column %s of `%s` is not a syntactically valid name.",
                        format_items(quote_items(bad)), arg), call = call)
  }
  keyf <- function(d) {
    switch(paste(key, collapse = "+"),
           treatment = as.character(d$treatment),
           mesocosm = as.character(d$mesocosm),
           time = format_time_key(d$time),
           "mesocosm+time" = paste(d$mesocosm, format_time_key(d$time), sep = "\u001f"))
  }
  k <- match(keyf(wide), keyf(tab))
  if (anyNA(k)) {
    miss <- unique(switch(paste(key, collapse = "+"),
                          treatment = paste("treatment", wide$treatment[is.na(k)]),
                          mesocosm = paste("mesocosm", wide$mesocosm[is.na(k)]),
                          time = paste("time", wide$time[is.na(k)]),
                          paste("mesocosm", wide$mesocosm[is.na(k)], "at time",
                                wide$time[is.na(k)])))
    abort_input(sprintf("`%s` has no row for %s.", arg, format_items(miss)), call = call)
  }
  varying <- "time" %in% key
  if (raw) {
    for (col in cols) wide[[col]] <- as.character(tab[[col]])[k]
    return(list(wide = wide, columns = cols, varying = varying))
  }
  info <- list()
  terms <- data.frame(name = cols, role = NA_character_, type = NA_character_,
                      stringsAsFactors = FALSE)
  factors <- list()
  for (j in seq_along(cols)) {
    col <- cols[j]
    x <- tab[[col]]
    if (is.logical(x)) x <- as.numeric(x)
    if (is.numeric(x)) {
      tmp <- data.frame(x = x)
      names(tmp) <- col
      check_numeric_column(tmp, col, allow_na = varying, arg = arg, call = call)
      wide[[col]] <- x[k]
      terms$type[j] <- "numeric"
      info[[length(info) + 1L]] <- data.frame(variable = col, source = "table",
                                              stringsAsFactors = FALSE)
    } else if (is.character(x) || is.factor(x)) {
      if (anyNA(x)) {
        abort_input(sprintf("Column '%s' of `%s` has missing values.", col, arg), call = call)
      }
      lev <- if (is.factor(x)) levels(droplevels(x)) else unique(as.character(x))
      if (length(lev) < 2L) {
        abort_input(sprintf("Column '%s' of `%s` has a single level.", col, arg), call = call)
      }
      ind <- make.names(paste0(col, "_", lev[-1L]))
      clash2 <- intersect(ind, c(reserved, cols))
      if (length(clash2) > 0L || anyDuplicated(ind)) {
        abort_input(sprintf(
          "The indicators of '%s' of `%s` (%s) clash with other names: rename its levels.",
          col, arg, format_items(quote_items(ind))), call = call)
      }
      xv <- as.character(x)[k]
      for (i in seq_along(ind)) wide[[ind[i]]] <- as.numeric(xv == lev[i + 1L])
      terms$type[j] <- "categorical"
      factors[[col]] <- list(levels = lev, reference = lev[1],
                             variables = stats::setNames(ind, lev[-1L]))
      info[[length(info) + 1L]] <- data.frame(variable = ind, source = "indicator", of = col,
                                              level = lev[-1L], stringsAsFactors = FALSE)
    } else {
      abort_input(sprintf(
        "Column '%s' of `%s` must be numeric, logical, text or a factor, not %s.", col, arg,
        class(x)[1]), call = call)
    }
  }
  info <- do.call(rbind, lapply(info, function(i) {
    i$unit <- NA_character_
    i$A <- NA_real_
    i$transform <- "none"
    i$role <- NA_character_
    sem_info(i)
  }))
  list(wide = wide, info = info, terms = terms, factors = factors, varying = varying)
}

# Variables of a term (a column as given): itself, or its indicators.
sem_term_variables <- function(name, factors) {
  if (name %in% names(factors)) unname(factors[[name]]$variables) else name
}

# Products of stressors: the variables and their information.
sem_products <- function(wide, interactions, terms, factors, used, call = sys.call(-1)) {
  empty <- list(wide = wide, info = NULL)
  if (isFALSE(interactions) || is.null(interactions)) {
    return(empty)
  }
  ex_terms <- terms$name[terms$role == "exposure"]
  if (isTRUE(interactions)) {
    if (length(ex_terms) < 2L) {
      abort_input("`interactions = TRUE` needs two or more stressors in `exposure`.",
                  call = call)
    }
    specs <- utils::combn(ex_terms, 2, simplify = FALSE)
  } else if (is.list(interactions) && length(interactions) > 0L &&
             all(vapply(interactions, is.character, logical(1)))) {
    specs <- list()
    for (s in interactions) {
      if (length(s) < 2L || anyNA(s) || anyDuplicated(s)) {
        abort_input("Each element of `interactions` must name two or more different columns.",
                    call = call)
      }
      unknown <- setdiff(s, terms$name)
      if (length(unknown) > 0L) {
        abort_input(sprintf(
          "%s %s not a column of `exposure` or `covariates`. Columns: %s.",
          format_items(quote_items(unknown)), if (length(unknown) == 1L) "is" else "are",
          format_items(quote_items(terms$name), max = Inf)), call = call)
      }
      for (m in seq(2L, length(s))) specs <- c(specs, utils::combn(s, m, simplify = FALSE))
    }
  } else {
    abort_input(paste("`interactions` must be FALSE, TRUE or a list of character vectors with",
                      "the columns whose interaction is wanted."), call = call)
  }
  specs <- specs[!duplicated(vapply(specs, function(s) paste(sort(s), collapse = "\u001f"),
                                    character(1)))]
  info <- list()
  for (s in specs) {
    parts <- lapply(s, sem_term_variables, factors = factors)
    grid <- expand.grid(parts, stringsAsFactors = FALSE)
    for (i in seq_len(nrow(grid))) {
      comps <- unlist(grid[i, ], use.names = FALSE)
      name <- paste(comps, collapse = "_x_")
      if (name %in% used) {
        abort_input(sprintf("The product '%s' has the name of another variable or column.",
                            name), call = call)
      }
      wide[[name]] <- Reduce(`*`, lapply(comps, function(v) wide[[v]]))
      info[[length(info) + 1L]] <- data.frame(variable = name, source = "product",
                                              of = paste(comps, collapse = ":"),
                                              stringsAsFactors = FALSE)
      used <- c(used, name)
    }
  }
  info <- do.call(rbind, lapply(info, function(i) {
    i$unit <- NA_character_
    i$A <- NA_real_
    i$transform <- "none"
    i$role <- "interaction"
    sem_info(i)
  }))
  list(wide = wide, info = info)
}

# Lags as a table of variable and lag.
sem_lag_spec <- function(lags, responses, call = sys.call(-1)) {
  whole <- function(x) is.numeric(x) && length(x) > 0L && !anyNA(x) && all(x >= 1) &&
    all(x == round(x))
  if (is.null(names(lags))) {
    if (length(lags) != 1L || !whole(lags)) {
      abort_input(paste("`lags` must be one positive whole number (for every response) or a",
                        "named list of lags (names: variables)."), call = call)
    }
    return(data.frame(variable = responses, lag = as.integer(lags), stringsAsFactors = FALSE))
  }
  if (any(!nzchar(names(lags))) || anyDuplicated(names(lags)) ||
      !all(vapply(lags, whole, logical(1)))) {
    abort_input("`lags` must name each variable once, with positive whole numbers as lags.",
                call = call)
  }
  out <- do.call(rbind, lapply(names(lags), function(v) {
    data.frame(variable = v, lag = as.integer(unique(lags[[v]])), stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL
  out
}

check_meso_sem_data <- function(x, arg = arg_name(substitute(x)), call = sys.call(-1)) {
  force(arg)
  if (!inherits(x, "meso_sem_data")) {
    abort_input(sprintf("`%s` must be the result of sem_data(), not %s.", arg,
                        describe_value(x)), call = call)
  }
  invisible(x)
}

#' @export
print.meso_sem_data <- function(x, ...) {
  v <- x$variables
  d <- x$data
  s <- x$settings
  cat("<meso_sem_data>\n")
  cat(sprintf("%d samples (%d mesocosms; times %s)\n", nrow(d), length(unique(d$mesocosm)),
              paste(format(s$times, trim = TRUE), collapse = ", ")))
  show <- function(label, role) {
    vv <- v$variable[v$role == role & v$source != "lag"]
    if (length(vv)) cat(sprintf("%s: %s\n", label, paste(vv, collapse = ", ")))
  }
  show("Exposure", "exposure")
  show("Interactions", "interaction")
  show("Covariates", "covariate")
  r <- v[v$role == "response" & v$source != "lag", ]
  cat(sprintf("Responses (%d): %s\n", nrow(r), paste(r$variable, collapse = ", ")))
  lg <- v$variable[v$source == "lag"]
  if (length(lg)) cat(sprintf("Lags: %s\n", paste(lg, collapse = ", ")))
  if (!is.null(s$by)) {
    cat(sprintf("Groups (%s): %s\n", s$by, paste(unique(d[[s$by]]), collapse = ", ")))
  }
  tr <- unique(r$transform)
  cat(sprintf("Transformation: %s\n", if (length(tr) == 1L) tr else "by variable (see $variables)"))
  if (x$diagnostics$n_incomplete > 0L) {
    cat(sprintf("Rows with unknown values: %d\n", x$diagnostics$n_incomplete))
  }
  if (nrow(x$diagnostics$dropped) > 0L) {
    cat(sprintf("Samples not in all the sources (left out): %d\n", nrow(x$diagnostics$dropped)))
  }
  invisible(x)
}
