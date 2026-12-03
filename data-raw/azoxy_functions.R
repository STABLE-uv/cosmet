# Functional endpoints of the mesocosm experiment of Amador et al. (2024),
# the data set `azoxy_functions`.
#
# Source: data-raw/azoxystrobin/functions.csv, written from the table of the
# structural equation model of the article (one row per mesocosm and sampling
# day of the communities; 24 mesocosms x 5 days): the decomposition rate of
# Populus leaves in litter bags (g/day), the colonisation rate of periphyton
# (biofilm) on polypropylene strips (mg/day) and the vertical growth of the
# macrophytes Myriophyllum spicatum and Ceratophyllum demersum (cm/day: the sum
# of the mean growth of the shoots of each species). The bags, strips and
# shoots were collected or measured every two weeks; each value is assigned to
# the sampling day of the communities as in the article. Growth was first
# measured on day 14, so the value of the macrophytes on day -7 (0 in the
# table) is unknown here (NA). See inst/COPYRIGHTS for the licence.
#
# The table numbers the mesocosms as in `azoxy_exposure` (1 to 24). Within a
# habitat and a concentration, the replicates of `azoxy` (tank "W-0-1" etc.)
# are the mesocosms in increasing order of their number: with this
# correspondence the totals of the groups of macroinvertebrates of the same
# table equal those of `azoxy` exactly.
#
# Packages used only here: usethis. Run from the package root, in a UTF-8
# locale: Rscript data-raw/azoxy_functions.R

src <- file.path("data-raw", "azoxystrobin", "functions.csv")
stopifnot(unname(tools::md5sum(src)) == "9e8541459922591fe0de279b67aa35d3")
raw <- utils::read.csv(src, stringsAsFactors = FALSE)
stopifnot(nrow(raw) == 120L, !anyNA(raw))

habitat <- c(A = "eutrophic_lake", U = "water_spring")[raw$treatment]
replicate <- stats::ave(raw$tank_number, raw$day, raw$treatment, raw$concentration, FUN = rank)
tank <- paste0(c(A = "W", U = "S")[raw$treatment], "-", raw$concentration, "-", replicate)

# The replicate of each mesocosm is the same on every day
stopifnot(all(tapply(tank, raw$tank_number, function(x) length(unique(x))) == 1L))

endpoints <- c(decomposition = "g/day", periphyton = "mg/day", macrophytes = "cm/day")
long <- do.call(rbind, lapply(names(endpoints), function(e) {
  data.frame(habitat = unname(habitat), tank = tank,
             mesocosm = sprintf("M%02d", raw$tank_number),
             concentration = as.integer(raw$concentration), day = as.numeric(raw$day), endpoint = e,
             value = raw[[e]], unit = unname(endpoints[e]), stringsAsFactors = FALSE)
}))
# Growth not yet measured before the first application
stopifnot(all(long$value[long$endpoint == "macrophytes" & long$day == -7] == 0))
long$value[long$endpoint == "macrophytes" & long$day == -7] <- NA_real_

azoxy_functions <- long[order(long$habitat, long$tank, long$day, long$endpoint,
                              method = "radix"), ]
rownames(azoxy_functions) <- NULL
stopifnot(nrow(azoxy_functions) == 360L,
          !anyDuplicated(azoxy_functions[c("tank", "day", "endpoint")]),
          sum(is.na(azoxy_functions$value)) == 24L)

# Same habitat and concentration as in the counts and the measured exposure
load(file.path("data", "azoxy.rda"))
load(file.path("data", "azoxy_exposure.rda"))
a <- unique(azoxy[c("tank", "habitat", "concentration")])
k <- match(azoxy_functions$tank, a$tank)
stopifnot(!anyNA(k), all(a$habitat[k] == azoxy_functions$habitat),
          all(a$concentration[k] == azoxy_functions$concentration))
e <- unique(azoxy_exposure[c("mesocosm", "habitat", "concentration")])
k <- match(azoxy_functions$mesocosm, e$mesocosm)
stopifnot(!anyNA(k), all(e$habitat[k] == azoxy_functions$habitat),
          all(e$concentration[k] == azoxy_functions$concentration))

usethis::use_data(azoxy_functions, overwrite = TRUE, compress = "xz")
