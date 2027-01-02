# SILS returns a valid output
# Example for CRAN checks:
# Executable in < 5 sec
data("gravity_no_zeros")

# Choose 5 countries for testing
countries_chosen <- c("AUS", "CHN", "GBR", "BRA", "CAN")
grav_small <- gravity_no_zeros[gravity_no_zeros$iso_o %in% countries_chosen, , drop = FALSE]

fit <- sils(
  dependent_variable = "flow",
  distance = "distw",
  additional_regressors = "rta",
  income_origin = "gdp_o",
  income_destination = "gdp_d",
  code_origin = "iso_o",
  code_destination = "iso_d",
  maxloop = 50,
  dec_places = 3,
  robust = FALSE,
  verbose = FALSE,
  data = grav_small
)

expect_inherits(fit, "lm")
