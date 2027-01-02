# DDM returns a valid output
# Example for CRAN checks:
# Executable in < 5 sec
data("gravity_no_zeros")

# Choose 5 countries for testing
countries_chosen <- c("AUS", "CHN", "GBR", "BRA", "CAN")
grav_small <- gravity_no_zeros[gravity_no_zeros$iso_o %in% countries_chosen, , drop = FALSE]

fit <- ddm(
  dependent_variable = "flow",
  distance = "distw",
  additional_regressors = c("rta", "comcur", "contig"),
  code_origin = "iso_o",
  code_destination = "iso_d",
  robust = FALSE,
  data = grav_small
)

expect_inherits(fit, "lm")

fit2 <- ddm(
  dependent_variable = "flow",
  distance = "distw",
  code_origin = "iso_o",
  code_destination = "iso_d",
  robust = FALSE,
  data = grav_small
)

expect_inherits(fit2, "lm")
