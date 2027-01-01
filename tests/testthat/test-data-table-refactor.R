test_that("data helpers preserve input and discard nonpositive or nonfinite values", {
  x <- data.table::data.table(distance = c(1, 0, NA, Inf, 4),
                              flow = c(2, 3, 4, 5, -1))
  original <- data.table::copy(x)
  filtered <- discard_unusable(x, c("distance", "flow"))
  expect_equal(filtered, original[1, ])
  logged <- log_distance(x, "distance")
  expect_equal(logged$dist_log, log(original$distance))
  expect_identical(x, original)
  expect_s3_class(log_distance(as.data.frame(x), "distance"), "data.frame")
})

test_that("grouped estimators retain their multilateral transformations", {
  set.seed(4)
  d <- expand.grid(origin = letters[1:4], destination = LETTERS[1:4],
                   stringsAsFactors = FALSE)
  d <- d[sample(nrow(d)), ]
  d$distance <- runif(nrow(d), 2, 20)
  d$flow <- runif(nrow(d), 10, 100)
  d$income_o <- runif(nrow(d), 20, 40)
  d$income_d <- runif(nrow(d), 20, 40)
  d$x <- runif(nrow(d))
  d$z <- runif(nrow(d))
  d$x[2] <- NA
  input <- data.table::as.data.table(d)
  original <- data.table::copy(input)
  common <- list(dependent_variable = "flow", distance = "distance",
                 additional_regressors = c("x", "z"),
                 code_origin = "origin", code_destination = "destination",
                 data = input)
  income <- list(income_origin = "income_o", income_destination = "income_d")
  mean_by <- function(x, group) ave(x, group, FUN = function(v) mean(v, na.rm = TRUE))
  sum_by <- function(x, group) ave(x, group, FUN = function(v) sum(v, na.rm = TRUE))
  demean <- function(x, overall) x - mean_by(x, d$origin) -
    mean_by(x, d$destination) + overall
  ly <- log(d$flow)
  ld <- log(d$distance)
  pooled_mean <- mean(c(d$x, d$z), na.rm = TRUE)
  expected_ddm <- lm(demean(ly, mean(ly)) ~ demean(ld, mean(ld)) +
                       demean(d$x, pooled_mean) + demean(d$z, pooled_mean) + 0)
  expect_equal(unname(coef(do.call(ddm, common))), unname(coef(expected_ddm)),
               tolerance = 1e-8)

  response <- log(d$flow / (d$income_o * d$income_d))
  expected_bvu <- lm(response ~ demean(ld, mean(ld)) +
                       demean(d$x, mean(d$x, na.rm = TRUE)) + demean(d$z, mean(d$z)))
  expect_equal(unname(coef(do.call(bvu, c(common, income)))),
               unname(coef(expected_bvu)), tolerance = 1e-8)

  world <- sum_by(d$income_d, d$origin)
  ti <- d$income_o / world
  tj <- d$income_d / world
  weighted <- function(x, total) x - sum_by(tj * x, d$origin) -
    sum_by(ti * x, d$destination) + total
  pooled_sum <- sum(ti * tj * d$x, na.rm = TRUE) + sum(ti * tj * d$z, na.rm = TRUE)
  expected_bvw <- lm(response ~ weighted(ld, sum(ti * tj * ld)) +
                       weighted(d$x, pooled_sum) + weighted(d$z, pooled_sum))
  expect_equal(unname(coef(do.call(bvw, c(common, income)))),
               unname(coef(expected_bvw)), tolerance = 1e-8)
  no_regressors <- common
  no_regressors$additional_regressors <- NULL
  expect_s3_class(do.call(bvw, c(no_regressors, income)), "lm")
  expect_identical(input, original)

  renamed <- data.table::copy(input)
  data.table::setnames(renamed, c("origin", "destination"), c("origin code", "destination code"))
  common$data <- renamed
  common$code_origin <- "origin code"
  common$code_destination <- "destination code"
  expect_equal(unname(coef(do.call(ddm, common))), unname(coef(expected_ddm)),
               tolerance = 1e-8)
})

test_that("tetrads handle missing pairs and leave data.table inputs unchanged", {
  data("gravity_no_zeros")
  d <- data.table::as.data.table(gravity_no_zeros)
  d <- d[iso_o %in% c("USA", "CAN", "MEX") &
           iso_d %in% c("USA", "CAN", "MEX", "JPN")]
  d <- d[!(iso_o == "CAN" & iso_d == "MEX")]
  original <- data.table::copy(d)
  fit <- tetrads("flow", "distw", "rta", "iso_o", "iso_d",
                 filter_origin = "USA", filter_destination = "JPN", data = d)
  expect_identical(d, original)
  d$ly <- log(d$flow)
  d$ld <- log(d$distw)
  key <- paste(d$iso_o, d$iso_d)
  ib <- match(paste(d$iso_o, "JPN"), key)
  aj <- match(paste("USA", d$iso_d), key)
  ab <- match("USA JPN", key)
  ok <- !is.na(ib) & !is.na(aj)
  transformed <- lapply(d[, c("ly", "ld", "rta"), with = FALSE], function(x) {
    x[ok] - x[ib[ok]] - x[aj[ok]] + x[ab]
  })
  expect_equal(unname(coef(fit)),
               unname(coef(lm(ly ~ ld + rta, data = as.data.frame(transformed)))),
               tolerance = 1e-8)
})

test_that("estimators do not modify data.table inputs", {
  data("gravity_zeros")
  d <- data.table::as.data.table(gravity_zeros)
  d <- d[iso_o %in% c("AUS", "CHN", "GBR", "BRA", "CAN")]
  original <- data.table::copy(d)
  common <- list(dependent_variable = "flow", distance = "distw",
                 additional_regressors = "rta", data = d)
  codes <- list(code_origin = "iso_o", code_destination = "iso_d")
  income <- list(income_origin = "gdp_o", income_destination = "gdp_d")
  for (case in list(
    list(gpml, common), list(nbpml, common), list(ppml, common),
    list(nls, common), list(tobit, common), list(et_tobit, common),
    list(ek_tobit, c(common, list(code_destination = "iso_d"))),
    list(fixed_effects, c(common, codes)), list(ols, c(common, codes, income)),
    list(sils, c(common, codes, income, list(maxloop = 3)))
  )) {
    suppressWarnings(do.call(case[[1]], case[[2]]))
    expect_identical(d, original)
  }
})
