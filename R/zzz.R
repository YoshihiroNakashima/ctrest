# Package-level global variable declarations (suppresses R CMD CHECK NOTEs)
utils::globalVariables(c(
  # NIMBLE node names used inside nimbleCode({}) blocks
  "alpha_dir", "r", "eps", "Y", ".", "WAIC",
  "group", "index", "lower", "parameter", "theta", "u", "upper",
  "returnType", "2.5%", "50%", "97.5%",
  "Indep", "N_detection_rep", "Variable",
  "act_data_pred", "alpha_Dirichlet",
  "beta_dens", "beta_density", "beta_stay",
  "censored", "group_stay", "loglact",
  "n.eff", "pred_t", "pred_y", "random_effect_stay",
  "camera_effect_density", "transect_effect_density",
  "sigma_camera_density", "sigma_transect_density",
  "species_effect_density", "species_effect_stay",
  "theta_stay", "y_rep",
  "log_scale_station", "re_stay_station", "stay_by_station", "group_stay_station", "X_stay_station",
  # bayes_rest_ssm node names
  "log_D", "D", "kappa", "z_proc", "z_season", "z_stay", "z_enter",
  "sigma_proc", "rho", "rho_raw", "sigma_season", "sigma_station", "u_raw", "u_bar", "Gmean", "station_group",
  "theta_obs", "mu", "log_mu", "log_offset", "count",
  "stay_grp", "stay_grp_stay", "act_grp", "enter_grp", "enter_grp_unit",
  "group_id", "period_id", "season_id", "station_id",
  "log_scale_stay", "scale_stay", "re_stay", "sigma_stay_group", "mean_stay", "has_shape",
  "eta_enter", "sigma_enter", "cum_p", "p_expected", "mean_pass_raw", "mean_pass",
  "cutpoint", "delta", "theta_enter", "N_judge", "model_rad", "negbin", "seasonal", "station_effect",
  "loglike_obs", "loglike_stay", "loglike_y", "c_time",
  "N_stay", "N_obs", "N_station", "N_period", "N_group", "N_season", "N_stay_group",
  "N_enter_group", "N_enter", "G", "rw_order", "stay_family",
  # dplyr / rlang pronouns used inside mutate/filter
  ".parsed_dt", ".diff_min", ".indep", ".pick_order"
))

# The log<- replacement function is used by NIMBLE's log(x) <- ... syntax.
if (getRversion() >= "2.15.1") {
  utils::globalVariables("log<-")
}

# Custom distribution: Dirichlet-Multinomial
# Used by bayes_rest_multi for the RAD-REST pass-count model.
# Workers redefine these via clusterEvalQ; this definition makes them available
# in the main process and for roxygen/devtools::check() to find.
ddirchmulti <- nimble::nimbleFunction(
  run = function(x     = double(1),
                 alpha = double(1),
                 size  = double(0),
                 log   = integer(0)) {
    returnType(double(0))
    logProb <- lgamma(size + 1) - sum(lgamma(x + 1)) +
               lgamma(sum(alpha)) - sum(lgamma(alpha)) +
               sum(lgamma(alpha + x)) - lgamma(sum(alpha) + size)
    if (log) return(logProb) else return(exp(logProb))
  }
)

rdirchmulti <- nimble::nimbleFunction(
  run = function(n     = integer(0),
                 alpha = double(1),
                 size  = double(0)) {
    returnType(double(1))
    if (n != 1) print("rdirchmulti only allows n = 1; using n = 1.")
    p <- rdirch(1, alpha)
    return(rmulti(1, size = size, prob = p))
  }
)
