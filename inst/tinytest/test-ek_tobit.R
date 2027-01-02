# EK Tobit returns a valid output
# Example for CRAN checks:
# Executable in < 5 sec
data("gravity_no_zeros")

# Choose 5 countries for testing
countries_chosen <- c("AUS", "CHN", "GBR", "BRA", "CAN")
grav_small <- gravity_no_zeros[gravity_no_zeros$iso_o %in% countries_chosen, , drop = FALSE]

grav_small$flow <- ifelse(grav_small$flow < 5, 0, grav_small$flow)
grav_small$lgdp_o <- log(grav_small$gdp_o)
grav_small$lgdp_d <- log(grav_small$gdp_d)

fit <- ek_tobit(
  dependent_variable = "flow",
  distance = "distw",
  additional_regressors = c("distw", "rta", "lgdp_o", "lgdp_d"),
  code_destination = "iso_d",
  robust = FALSE,
  data = grav_small
)

expect_inherits(fit, "survreg")
