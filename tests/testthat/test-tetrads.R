context("test-gravity.R")

test_that("Tetrads returns a valid output", {
  # Example for CRAN checks:
  # Executable in < 5 sec
  library(dplyr)
  data("gravity_no_zeros")

  # Choose 5 countries for testing
  countries_chosen <- c("AUS", "CHN", "GBR", "BRA", "CAN")
  grav_small <- filter(gravity_no_zeros, iso_o %in% countries_chosen)

  fit <- tetrads(
    dependent_variable = "flow",
    distance = "distw",
    additional_regressors = "rta",
    code_origin = "iso_o",
    code_destination = "iso_d",
    filter_origin = countries_chosen[1],
    filter_destination = countries_chosen[2],
    multiway = FALSE,
    data = grav_small
  )

  expect_is(fit, "lm")
})

test_that("Tetrads multiway = TRUE clusters by origin and destination", {
  data("gravity_no_zeros")
  d <- gravity_no_zeros
  ref_o <- "USA"
  ref_d <- "JPN"

  fit <- tetrads(
    dependent_variable = "flow",
    distance = "distw",
    additional_regressors = "rta",
    code_origin = "iso_o",
    code_destination = "iso_d",
    filter_origin = ref_o,
    filter_destination = ref_d,
    multiway = TRUE,
    data = d
  )

  # tetrads built by hand: x_ij - x_iB - x_Aj + x_AB
  d <- d[d$flow > 0 & d$distw > 0, ]
  d$ly <- log(d$flow)
  d$ld <- log(d$distw)
  key <- paste(d$iso_o, d$iso_d)
  i_b <- match(paste(d$iso_o, ref_d), key)
  a_j <- match(paste(ref_o, d$iso_d), key)
  a_b <- match(paste(ref_o, ref_d), key)
  ok <- !is.na(i_b) & !is.na(a_j)
  tt <- d[ok, c("iso_o", "iso_d")]
  for (v in c("ly", "ld", "rta")) {
    tt[[v]] <- d[[v]][ok] - d[[v]][i_b[ok]] - d[[v]][a_j[ok]] + d[[v]][a_b]
  }
  m <- stats::lm(ly ~ ld + rta, data = tt)
  se_cgm <- sqrt(diag(multiwayvcov::cluster.vcov(m, tt[, c("iso_o", "iso_d")])))

  expect_equal(unname(fit[, "Estimate"]), unname(stats::coef(m)), tolerance = 1e-8)
  expect_equal(unname(fit[, "Std. Error"]), unname(se_cgm), tolerance = 1e-8)
})
