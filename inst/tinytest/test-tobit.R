# Tobit returns a valid output
# Example for CRAN checks:
# Executable in < 5 sec
data("gravity_no_zeros")

# Choose 5 countries for testing
countries_chosen <- c("AUS", "CHN", "GBR", "BRA", "CAN")
grav_small <- gravity_no_zeros[gravity_no_zeros$iso_o %in% countries_chosen, , drop = FALSE]

grav_small$lgdp_o <- log(grav_small$gdp_o)
grav_small$lgdp_d <- log(grav_small$gdp_d)

fit <- tobit(
  dependent_variable = "flow",
  distance = "distw",
  additional_regressors = c("rta", "lgdp_o", "lgdp_d"),
  added_constant = 1,
  data = grav_small
)

expect_inherits(fit, "censReg")
