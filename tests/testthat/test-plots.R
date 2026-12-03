# Boxes (inches, in the viewport of the panel) of the labels that ggrepel has
# placed in the plot on the current device, and the right edge of each label
# on the device (inches from its left edge); call after print() and
# grid::grid.force().
repel_label_boxes <- function() {
  ls <- grid::grid.ls(print = FALSE, viewports = TRUE, fullNames = FALSE)
  rows <- grep("^textrepelgrob", ls$name)
  boxes <- lapply(rows, function(j) {
    vp <- strsplit(ls$vpPath[j], "::", fixed = TRUE)[[1]][-1]
    grid::upViewport(0)
    grid::downViewport(do.call(grid::vpPath, as.list(vp)))
    label <- grid::grid.get(ls$name[j])
    data.frame(
      left = grid::convertX(grid::grobX(label, "west"), "inches", valueOnly = TRUE),
      right = grid::convertX(grid::grobX(label, "east"), "inches", valueOnly = TRUE),
      bottom = grid::convertY(grid::grobY(label, "south"), "inches", valueOnly = TRUE),
      top = grid::convertY(grid::grobY(label, "north"), "inches", valueOnly = TRUE),
      device_right = grid::deviceLoc(grid::grobX(label, "east"), grid::grobY(label, "north"),
                                     valueOnly = TRUE)$x,
      device_left = grid::deviceLoc(grid::grobX(label, "west"), grid::grobY(label, "north"),
                                    valueOnly = TRUE)$x
    )
  })
  grid::upViewport(0)
  do.call(rbind, boxes)
}

test_that("plots are built from the results", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggrepel")
  skip_if_not_installed("patchwork")
  d <- azoxy_macro(taxa = c("Chironomini", "Micronecta", "Caenidae", "Cloeon"))
  tw <- test_control(d, method = "williams", n_sim = 9999)
  noec <- derive_noec(tw, pre_times = -7)
  prc <- fit_prc(d)
  p1 <- plot_prc(prc, min_weight = 0.1)
  expect_s3_class(p1, "patchwork")
  p2 <- plot_noec(noec)
  expect_s3_class(p2, "ggplot")
  expect_s3_class(plot_noec(noec, selected = TRUE), "ggplot")
  expect_s3_class(plot_timecourse(d, taxa = "Cloeon", show_replicates = TRUE), "ggplot")
  expect_s3_class(plot_mdd(calc_mdd(tw)), "ggplot")
  out <- withr::local_tempfile(fileext = ".png")
  grDevices::png(out)
  print(p1)
  print(p2)
  grDevices::dev.off()
  expect_true(file.exists(out))
})

test_that("plot options are checked", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggrepel")
  skip_if_not_installed("patchwork")
  d <- azoxy_macro(taxa = c("Chironomini", "Micronecta"))
  prc <- fit_prc(d)
  expect_error(plot_prc(prc, min_weight = 100), "min_weight")
  expect_error(plot_prc(prc, colours = c("red", "blue")), "one colour per treatment")
  expect_s3_class(plot_prc(prc, colours = c("grey40", "#2c7fb8", "#41ab5d", "#d7301f"),
                           labels = c("Control", "Low", "Mid", "High")), "patchwork")
  expect_error(plot_timecourse(d), "taxa")
  expect_error(plot_mdd(calc_mdd(test_control(d, method = "dunnett")), concentration = 5),
               "must be one of")
})

test_that("the plots take a colour map of viridisLite", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("viridisLite")
  lev <- c("0", "2", "20", "200")
  expect_identical(unname(treatment_colours(lev)),
                   c("grey45", viridisLite::viridis(3, begin = 0.15, end = 0.75, direction = -1)))
  expect_identical(unname(treatment_colours(lev, palette = "magma")),
                   c("grey45", viridisLite::magma(3, begin = 0.15, end = 0.75, direction = -1)))
  expect_identical(class_fills(4L, "cividis"), viridisLite::cividis(4, begin = 0.15, end = 0.8))
  d <- azoxy_macro(taxa = c("Chironomini", "Micronecta", "Caenidae", "Cloeon"))
  tw <- test_control(d, method = "dunnett")
  noec <- derive_noec(tw, pre_times = -7)
  # Fills of the classes (not the light grey of no effect or the white of the
  # cells without a test); without palette, the plots take cosmet.palette.
  fills <- function(p) {
    setdiff(unique(ggplot2::layer_data(p, 1L)$fill), c("#f0efec", "#ffffff", NA))
  }
  expect_true(all(fills(plot_noec(noec)) %in% viridisLite::viridis(3, begin = 0.15, end = 0.8)))
  expect_true(all(fills(plot_mdd(calc_mdd(tw), palette = "rocket")) %in%
                    viridisLite::rocket(4, begin = 0.15, end = 0.8)))
  withr::local_options(cosmet.palette = "mako")
  expect_true(all(fills(plot_noec(noec)) %in% viridisLite::mako(3, begin = 0.15, end = 0.8)))
  colours <- unique(ggplot2::layer_data(plot_timecourse(d, taxa = "Cloeon"), 2L)$colour)
  expect_setequal(colours, c("grey45", viridisLite::mako(3, begin = 0.15, end = 0.75)))
  expect_error(plot_noec(noec, palette = "turbo"), "must be one of",
               class = "cosmet_error_input")
  withr::local_options(cosmet.palette = "rainbow")
  expect_error(plot_mdd(calc_mdd(tw)), "`palette` must be one of", class = "cosmet_error_input")
})

test_that("the names of the taxa do not overlap in the panel of weights", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggrepel")
  skip_if_not_installed("patchwork")
  # Five taxa with almost the same weight
  d <- azoxy_macro()
  prc <- fit_prc(d)
  p <- plot_prc(prc, min_weight = 0.05)
  weights <- p[[3]]
  repel <- vapply(weights$layers, function(l) inherits(l$geom, "GeomTextRepel"), logical(1))
  expect_identical(sum(repel), 1L)
  layer <- weights$layers[[which(repel)]]
  expect_identical(layer$geom_params$direction, "y")
  expect_identical(layer$geom_params$max.overlaps, Inf)
  # Every taxon keeps its label, drawn once
  labelled <- prc$weights[!is.na(prc$weights$bk) & abs(prc$weights$bk) >= 0.05, ]
  expect_setequal(ggplot2::layer_data(weights, which(repel))$label,
                  sprintf("%s  (%+.2f)", labelled$taxon, labelled$bk))
  # Positions of the labels after drawing: no two boxes overlap
  out <- withr::local_tempfile(fileext = ".pdf")
  grDevices::pdf(out, width = 7, height = 5)
  withr::defer(grDevices::dev.off())
  print(p)
  grid::grid.force()
  boxes <- repel_label_boxes()
  expect_identical(nrow(boxes), nrow(labelled))
  overlap <- outer(seq_len(nrow(boxes)), seq_len(nrow(boxes)), Vectorize(function(i, j) {
    i < j && boxes$bottom[i] < boxes$top[j] && boxes$bottom[j] < boxes$top[i] &&
      boxes$left[i] < boxes$right[j] && boxes$left[j] < boxes$right[i]
  }))
  expect_false(any(overlap))
})

test_that("the names of the taxa fit in the figure, also with a theme added", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggrepel")
  skip_if_not_installed("patchwork")
  prc <- fit_prc(azoxy_macro())
  # The room of the labels does not come from the theme, so a theme added
  # to the plot (with &) does not take it away.
  plots <- list(plot_prc(prc), plot_prc(prc, label_size = 4),
                plot_prc(prc) & ggplot2::theme_bw(),
                plot_prc(prc) & ggplot2::theme(plot.margin = ggplot2::margin(5, 5, 5, 5)))
  for (p in plots) {
    out <- withr::local_tempfile(fileext = ".png")
    grDevices::png(out, width = 5, height = 4, units = "in", res = 100)
    print(p)
    grid::grid.force()
    right <- repel_label_boxes()$device_right
    width <- grDevices::dev.size("in")[1]
    grDevices::dev.off()
    expect_true(length(right) > 0L && all(right <= width))
  }
})

test_that("the names of the taxa fit in the figure in a wider font", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggrepel")
  skip_if_not_installed("patchwork")
  prc <- fit_prc(azoxy_macro())
  # A font for the labels of ggrepel set as a default of the geom (as a book
  # may do): the column of the labels is measured with it, and the labels
  # all start at the edge of the panel (within the 0.02 inches or so that
  # ggrepel leaves between them in any font; without the fix, labels in a
  # wider font started up to 0.2 inches further right, the longer the
  # further).
  geom <- ggrepel::GeomTextRepel
  old <- geom$default_aes
  withr::defer(geom$default_aes <- old)
  for (family in c("mono", "serif")) {
    ggplot2::update_geom_defaults(ggrepel::GeomTextRepel, list(family = family))
    p <- plot_prc(prc)
    out <- withr::local_tempfile(fileext = ".png")
    grDevices::png(out, width = 5, height = 4, units = "in", res = 100)
    print(p)
    grid::grid.force()
    boxes <- repel_label_boxes()
    width <- grDevices::dev.size("in")[1]
    grDevices::dev.off()
    expect_true(nrow(boxes) > 0L && all(boxes$device_right <= width), label = family)
    expect_lt(diff(range(boxes$device_left)), 0.05)
  }
})

test_that("the column of the labels is as wide as the longest one", {
  skip_if_not_installed("ggplot2")
  labels <- c("Short  (+0.10)", "A much longer name of a taxon  (+1.23)", "Mid name  (-0.50)")
  out <- withr::local_tempfile(fileext = ".png")
  grDevices::png(out, width = 5, height = 4, units = "in", res = 100)
  withr::defer(grDevices::dev.off())
  font <- label_font(3)
  width_of <- function(label, family) {
    grid::convertWidth(grid::grobWidth(grid::textGrob(
      label, gp = grid::gpar(fontsize = 3 * ggplot2::.pt, fontfamily = family)
    )), "in", valueOnly = TRUE)
  }
  column <- function() grid::convertWidth(label_width_unit(labels, font), "in", valueOnly = TRUE)
  # Not the width of the first label, which grid gives to a text grob with
  # several labels
  expect_equal(column(), max(vapply(labels, width_of, numeric(1), family = "")))
  # The font recorded when the plot is built is the one measured
  font$family <- "mono"
  expect_equal(column(), max(vapply(labels, width_of, numeric(1), family = "mono")))
})

test_that("plots explain how to install a missing package", {
  local_mocked_bindings(is_installed = function(pkg) FALSE)
  d <- azoxy_macro(taxa = c("Chironomini", "Micronecta"))
  expect_error(plot_prc(fit_prc(d)), class = "cosmet_error_missing_package")
  expect_error(plot_timecourse(d, taxa = "Chironomini"), "install.packages")
})

test_that("plot_prc() names ggrepel when it is missing", {
  local_mocked_bindings(is_installed = function(pkg) pkg != "ggrepel")
  d <- azoxy_macro(taxa = c("Chironomini", "Micronecta"))
  expect_error(plot_prc(fit_prc(d)), "ggrepel", class = "cosmet_error_missing_package")
})
