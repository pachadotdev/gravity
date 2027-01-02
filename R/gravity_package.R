#' gravity exported operators and S3 methods
#' The following functions are imported and then re-exported
#' from the gravity package to avoid listing Depends of gravity.
#' @import data.table
#' @importFrom survival Surv
#' @importFrom multiwayvcov cluster.vcov
#' @importFrom lmtest coeftest
#' @importFrom stats lm as.formula glm
#' @importFrom censReg censReg
#' @importFrom utils globalVariables
#' @importFrom Rdpack reprompt
#' @name gravity-exports
#' @aliases gravity-exports
#' @keywords internal
NULL

utils::globalVariables(c(".SD", ":=", "dist_log", "y_log", "theta_i", "theta_j",
                  "P_i", "P_j", "t_ij", "y_log_ek", "dist_log_mr", "dm1",
                  "dm2", "exportmin", "flows_ek1", "flows_ek2", "inc_world",
                  "m1", "m2", "mean_dist_log_1", "mean_dist_log_2", "mr1",
                  "mr2", "mr_dist_1", "mr_dist_2", "value", "y_log_bvu",
                  "y_log_bvw", "y_log_sils", "y_log_tetrads", "ym1", "ym2"))
