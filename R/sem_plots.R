# Path diagram -----------------------------------------------------------------------

#' Path diagram of a structural equation model
#'
#' `plot_sem()` draws the variables of a structural equation model and its
#' paths: regressions as arrows, coloured by the sign of their standardized
#' coefficient and labelled with it, and residual covariances as dashed grey
#' arcs, in the style of Figure 7 of Amador et al. (2024). Before fitting, it
#' draws the hypothesised paths of a model.
#'
#' @param x A [fit_sem()] result, or a [sem_model()] (paths without
#'   coefficients).
#' @param layout `NULL` (default) or a data frame with the columns `variable`,
#'   `x` and `y`, the position of each variable. By default the groups (from
#'   [group_totals()]) go in the top row, their lags below them, the
#'   stressors, their products and the covariates in the middle and the other
#'   responses (such as functional endpoints) at the bottom.
#' @param show `"significant"` (default: only the paths with p < `alpha` of
#'   the fit, as in the article) or `"all"` (the others dashed and grey).
#' @param covariances `TRUE` (default) to draw the residual covariances (those
#'   that `show` keeps).
#' @param labels `NULL` or a named character vector of labels for the
#'   variables (for example `c(lake = "Eutrophic lake")`). By default the
#'   names of the variables, with indicators as `temperature: heatwave`,
#'   products with a multiplication sign and lags as `phytoplankton (lag 1)`.
#' @param r2 `TRUE` (default) to write the R² of each response under its
#'   name.
#' @param colours Two colours, for positive and negative coefficients
#'   (default blue and vermillion of the Okabe-Ito palette).
#' @param digits Digits of the coefficients (default 2).
#'
#' @return A ggplot object.
#'
#' @details Asterisks mark p < 0.05 (`*`) and p < 0.01 (`**`). The sign is
#'   in the label as well as in the colour. Paths between variables of the
#'   same row are drawn as arcs above the top row or below the bottom row.
#'
#' @references
#' Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
#' Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
#' fungicide azoxystrobin in two habitats representative of Mediterranean
#' coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267, 106828.
#' \doi{10.1016/j.aquatox.2023.106828}
#'
#' @seealso [fit_sem()].
#' @export
#' @examplesIf all(vapply(c("lavaan", "ggplot2"), requireNamespace, logical(1), quietly = TRUE))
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
#' fit <- fit_sem(sem_model(sd, structure = "none", paths = amador2024_paths()),
#'                engine = "lavaan", repeated = "ignore")
#' plot_sem(fit, labels = c(concentration = "Azoxystrobin", lake = "Eutrophic lake"))
plot_sem <- function(x, layout = NULL, show = "significant", covariances = TRUE, labels = NULL,
                     r2 = TRUE, colours = c("#0072B2", "#D55E00"), digits = 2) {
  check_installed("ggplot2", "plot structural equation models")
  if (inherits(x, "meso_sem_multigroup")) {
    abort_input(sprintf(
      "`x` is a multigroup fit: plot one group, such as plot_sem(x$fits[[\"%s\"]]).",
      x$settings$levels[1]))
  }
  if (inherits(x, "meso_sem")) {
    model <- x$model
    fitted <- TRUE
  } else if (inherits(x, "meso_sem_model")) {
    model <- x
    fitted <- FALSE
  } else {
    abort_input("`x` must be the result of fit_sem() or sem_model().")
  }
  check_choice(show, c("significant", "all"))
  check_flag(covariances)
  check_flag(r2)
  if (!is.character(colours) || length(colours) != 2L) {
    abort_input("`colours` must be two colours: positive and negative coefficients.")
  }
  check_number(digits, lower = 0)
  vars <- c(model$settings$exogenous, model$settings$responses)
  lab <- sem_default_labels(vars, model$data$variables)
  if (!is.null(labels)) {
    if (!is.character(labels) || is.null(names(labels))) {
      abort_input("`labels` must be a named character vector.")
    }
    k <- intersect(names(labels), vars)
    lab[k] <- labels[k]
  }
  pos <- sem_layout(model, layout, lab)
  # A row wider than the plot: the text shrinks until it fits (down to 55 %)
  shrink <- 1
  if (is.null(layout)) {
    span <- diff(range(pos$x)) + 2 * max(sem_half_width(lab[pos$variable], 0.022))
    if (span > 1.12) {
      shrink <- max(0.55, 1.12 / span)
      pos <- sem_layout(model, layout, lab, scale = shrink)
    }
  }
  if (fitted) {
    e <- x$coefficients
  } else {
    e <- model$paths[c("from", "to", "type")]
    e$std_estimate <- NA_real_
    e$p_value <- NA_real_
    e$significant <- TRUE
  }
  if (show == "significant") e <- e[e$significant, , drop = FALSE]
  if (!covariances) e <- e[e$type == "regression", , drop = FALSE]

  # Nodes: name, and R2 of the responses in a second line
  nodes <- pos
  nodes$label <- unname(lab[nodes$variable])
  if (fitted && r2) {
    k <- match(nodes$variable, x$r2$variable)
    has <- !is.na(k) & !is.na(x$r2$r2[k])
    nodes$label[has] <- paste0(nodes$label[has], "\nR\u00b2 = ",
                               formatC(x$r2$r2[k[has]], digits = 2, format = "f"))
  }
  nodes$fill <- ifelse(nodes$variable %in% model$settings$exogenous, "grey92", "white")
  # approximate half sizes of the boxes, in data units (rows are 1 apart, x in [0, 1])
  lines <- strsplit(nodes$label, "\n", fixed = TRUE)
  nodes$hw <- sem_half_width(nodes$label, 0.022) * shrink
  nodes$hh <- ifelse(lengths(lines) > 1L, 0.105, 0.065) * shrink

  geo <- sem_edge_geometry(e, nodes)
  e <- geo$edges
  sig <- !is.na(e$p_value) & e$significant
  e$colour <- ifelse(e$type == "covariance" | !fitted, "grey45",
                     ifelse(!sig, "grey65",
                            ifelse(e$std_estimate >= 0, colours[1], colours[2])))
  e$linetype <- ifelse(e$type == "covariance", "dashed",
                       ifelse(fitted & !sig, "dotted", "solid"))
  stars <- ifelse(is.na(e$p_value), "", ifelse(e$p_value < 0.01, "**",
                                               ifelse(e$p_value < 0.05, "*", "")))
  e$label <- ifelse(is.na(e$std_estimate), "",
                    paste0(formatC(e$std_estimate, digits = digits, format = "f"), stars))
  e$label <- sub("^-", "\u2212", e$label)
  pts <- geo$points
  pts$colour <- e$colour[match(pts$edge, e$edge)]
  pts$linetype <- e$linetype[match(pts$edge, e$edge)]

  p <- ggplot2::ggplot()
  for (cov in c(FALSE, TRUE)) {
    pp <- pts[pts$edge %in% e$edge[(e$type == "covariance") == cov], , drop = FALSE]
    if (nrow(pp) == 0L) next
    p <- p + ggplot2::geom_path(
      data = pp,
      ggplot2::aes(x = .data$x, y = .data$y, group = .data$edge, colour = .data$colour,
                   linetype = .data$linetype),
      arrow = ggplot2::arrow(length = grid::unit(2.2, "mm"), type = "closed",
                             ends = if (cov) "both" else "last"),
      linewidth = 0.55, linejoin = "round")
  }
  lab_e <- e[nzchar(e$label), , drop = FALSE]
  if (nrow(lab_e) > 0L) {
    p <- p + do.call(ggplot2::geom_label, c(list(
      data = lab_e, mapping = ggplot2::aes(x = .data$lx, y = .data$ly, label = .data$label,
                                           colour = .data$colour),
      size = 3 * shrink, label.padding = grid::unit(0.1, "lines"), fill = "white"),
      label_no_border()))
  }
  p <- p + ggplot2::geom_label(
    data = nodes, ggplot2::aes(x = .data$x, y = .data$y, label = .data$label, fill = .data$fill),
    size = 3.3 * shrink, lineheight = 0.95, label.padding = grid::unit(0.35 * shrink, "lines"),
    colour = "grey15")
  xr <- range(c(pos$x, pts$x))
  yr <- range(c(pos$y, pts$y))
  p + ggplot2::scale_colour_identity() + ggplot2::scale_fill_identity() +
    ggplot2::scale_linetype_identity() +
    ggplot2::coord_cartesian(xlim = xr + c(-0.12, 0.12), ylim = yr + c(-0.2, 0.2),
                             clip = "off") +
    ggplot2::labs(caption = if (fitted) paste0(
      "Standardized coefficients; blue: positive, vermillion: negative; ",
      "dashed: residual covariances; ",
      if (show == "all") sprintf("dotted grey: regressions with p \u2265 %s; ",
                                 format(x$settings$alpha)) else "",
      "* p < 0.05, ** p < 0.01") else
        "Hypothesised paths; dashed: residual covariances") +
    ggplot2::theme_void(base_size = 11) +
    ggplot2::theme(plot.caption = ggplot2::element_text(colour = "grey35", size = 8,
                                                        hjust = 0),
                   plot.margin = ggplot2::margin(10, 10, 10, 10))
}

# Points of every edge (straight segments, or quadratic Bezier curves for the
# edges between boxes of the same row and for the covariances between rows) and
# the position of their labels.
sem_edge_geometry <- function(e, nodes) {
  e$edge <- seq_len(nrow(e))
  if (nrow(e) == 0L) {
    e$lx <- e$ly <- numeric()
    return(list(edges = e, points = data.frame(edge = integer(), x = numeric(),
                                               y = numeric())))
  }
  k0 <- match(e$from, nodes$variable)
  k1 <- match(e$to, nodes$variable)
  x0 <- nodes$x[k0]
  y0 <- nodes$y[k0]
  x1 <- nodes$x[k1]
  y1 <- nodes$y[k1]
  top <- max(nodes$y)
  border <- function(xc, yc, hw, hh, dx, dy) {
    t <- pmin(ifelse(dx == 0, Inf, hw / abs(dx)), ifelse(dy == 0, Inf, hh / abs(dy)))
    cbind(xc + t * dx, yc + t * dy)
  }
  # arcs that share a box leave it at different points: the longer the arc,
  # the farther from the centre, on the side of the other box
  same <- abs(y0 - y1) < 1e-9
  off0 <- off1 <- numeric(nrow(e))
  for (k in unique(c(k0[same], k1[same]))) {
    for (side in c(-1, 1)) {
      i0 <- which(same & k0 == k & sign(x1 - x0) == side)
      i1 <- which(same & k1 == k & sign(x0 - x1) == side)
      dist <- c(abs(x1[i0] - x0[i0]), abs(x0[i1] - x1[i1]))
      if (!length(dist)) next
      r <- rank(dist, ties.method = "first")
      o <- side * nodes$hw[k] * (0.15 + 0.6 * (r - 1) / max(1, length(r) - 1)) *
        (length(r) > 1)
      off0[i0] <- o[seq_along(i0)]
      off1[i1] <- o[length(i0) + seq_along(i1)]
    }
  }
  pts <- vector("list", nrow(e))
  lx <- ly <- numeric(nrow(e))
  straight <- rep(FALSE, nrow(e))
  for (i in seq_len(nrow(e))) {
    same_row <- abs(y0[i] - y1[i]) < 1e-9
    if (same_row) {
      up <- y0[i] >= top - 1e-9
      sgn <- if (up) 1 else -1
      a <- c(x0[i] + off0[i], y0[i] + sgn * nodes$hh[k0[i]])
      b <- c(x1[i] + off1[i], y1[i] + sgn * nodes$hh[k1[i]])
      h <- sgn * (0.16 + 0.35 * abs(x1[i] - x0[i]))
      ctrl <- c((a[1] + b[1]) / 2, (a[2] + b[2]) / 2 + 2 * h)
    } else {
      dx <- x1[i] - x0[i]
      dy <- y1[i] - y0[i]
      a <- border(x0[i], y0[i], nodes$hw[k0[i]], nodes$hh[k0[i]], dx, dy)[1, ]
      b <- border(x1[i], y1[i], nodes$hw[k1[i]], nodes$hh[k1[i]], -dx, -dy)[1, ]
      if (e$type[i] == "covariance") {
        # bend sideways, away from the boxes of the middle row
        n <- c(-(b[2] - a[2]), b[1] - a[1])
        n <- n / sqrt(sum(n^2))
        ctrl <- (a + b) / 2 + 0.25 * n
      } else {
        straight[i] <- TRUE
        ctrl <- NULL
      }
    }
    if (is.null(ctrl)) {
      pts[[i]] <- data.frame(edge = i, x = c(a[1], b[1]), y = c(a[2], b[2]))
    } else {
      t <- seq(0, 1, length.out = 41)
      bx <- (1 - t)^2 * a[1] + 2 * (1 - t) * t * ctrl[1] + t^2 * b[1]
      by <- (1 - t)^2 * a[2] + 2 * (1 - t) * t * ctrl[2] + t^2 * b[2]
      pts[[i]] <- data.frame(edge = i, x = bx, y = by)
      lx[i] <- bx[21]
      ly[i] <- by[21]
    }
  }
  # labels of the straight edges: the first point along the edge that is not
  # too close to labels already placed or to the boxes
  placed <- cbind(c(lx[!straight]), c(ly[!straight]))
  cand_t <- c(0.5, 0.4, 0.6, 0.3, 0.7, 0.25, 0.75)
  for (i in which(straight)) {
    seg <- pts[[i]]
    best <- NULL
    best_d <- -Inf
    for (t in cand_t) {
      cx <- seg$x[1] + t * (seg$x[2] - seg$x[1])
      cy <- seg$y[1] + t * (seg$y[2] - seg$y[1])
      dl <- if (nrow(placed)) min(pmax(abs(placed[, 1] - cx) / 0.075,
                                       abs(placed[, 2] - cy) / 0.06)) else Inf
      dn <- min(pmax(abs(nodes$x - cx) / (nodes$hw + 0.04), abs(nodes$y - cy) / (nodes$hh + 0.04)))
      d <- min(dl, dn)
      if (d >= 1) {
        best <- c(cx, cy)
        break
      }
      if (d > best_d) {
        best_d <- d
        best <- c(cx, cy)
      }
    }
    lx[i] <- best[1]
    ly[i] <- best[2]
    placed <- rbind(placed, best)
  }
  e$lx <- lx
  e$ly <- ly
  list(edges = e, points = do.call(rbind, pts))
}

# Labels without border: `linewidth` from ggplot2 3.5.0, `label.size` before.
label_no_border <- function() {
  if (utils::packageVersion("ggplot2") >= "3.5.0") list(linewidth = 0) else list(label.size = 0)
}

# Positions of the variables: groups on top, their lags below, exogenous in
# the middle, other responses at the bottom (rows without variables are skipped).
# Approximate half width of the box of a label, in data units (x in [0, 1]):
# its longest line, and a padding.
sem_half_width <- function(labels, pad) {
  vapply(strsplit(labels, "\n", fixed = TRUE), function(x) max(nchar(x)), numeric(1)) * 0.0052 +
    pad
}

sem_layout <- function(model, layout, labels = NULL, scale = 1, call = sys.call(-1)) {
  vars <- c(model$settings$exogenous, model$settings$responses)
  if (!is.null(layout)) {
    check_data_frame(layout, call = call)
    check_columns(layout, c("variable", "x", "y"), arg = "layout", call = call)
    miss <- setdiff(vars, layout$variable)
    if (length(miss) > 0L) {
      abort_input(sprintf("`layout` has no position for %s.", format_items(quote_items(miss))),
                  call = call)
    }
    check_numeric_column(layout, "x", arg = "layout", call = call)
    check_numeric_column(layout, "y", arg = "layout", call = call)
    out <- layout[match(vars, layout$variable), c("variable", "x", "y")]
    rownames(out) <- NULL
    return(out)
  }
  v <- model$data$variables
  src <- v$source[match(vars, v$variable)]
  role <- v$role[match(vars, v$variable)]
  groups <- vars[src %in% "groups"]
  groups <- groups[order(group_rank(groups), groups)]
  lagged <- vars[src %in% "lag"]
  exo <- vars[!vars %in% c(groups, lagged) & role %in% c("exposure", "interaction", "covariate")]
  other <- setdiff(vars, c(groups, lagged, exo))
  rows <- list(groups, lagged, exo, other)
  rows <- rows[vapply(rows, length, integer(1)) > 0L]
  y <- rev(seq_along(rows) - 1L)
  # half widths of the boxes (as in plot_sem()), to keep them apart
  half <- function(r) {
    sem_half_width(if (is.null(labels)) r else unname(labels[r]), 0.06) * scale
  }
  out <- do.call(rbind, lapply(seq_along(rows), function(i) {
    r <- rows[[i]]
    n <- length(r)
    x <- if (n == 1L) 0.5 else (seq_len(n) - 1) / (n - 1)
    if (n == 2L) x <- c(0.3, 0.7)
    if (length(rows[[i]]) <= 3L && n > 2L) x <- 0.2 + 0.6 * x
    if (n > 1L) {
      hw <- half(r)
      need <- hw[-n] + hw[-1L]
      if (any(diff(x) < need)) {
        x <- c(0, cumsum(need))
        x <- x - mean(range(x)) + 0.5
      }
    }
    data.frame(variable = r, x = x, y = y[i], stringsAsFactors = FALSE)
  }))
  out
}

# Labels of the variables: indicators as "column: level", products with a
# multiplication sign and lags with their delay.
sem_default_labels <- function(vars, v) {
  lab <- stats::setNames(vars, vars)
  one <- function(x) {
    i <- match(x, v$variable)
    if (is.na(i)) return(x)
    switch(v$source[i],
           indicator = paste0(v$of[i], ": ", v$level[i]),
           product = paste(vapply(strsplit(v$of[i], ":", fixed = TRUE)[[1]], one, character(1)),
                           collapse = " \u00d7\n"),
           lag = paste0(one(v$of[i]), " (lag ", v$lag[i], ")"),
           x)
  }
  lab[] <- vapply(vars, one, character(1))
  lab
}
