#' Bayesian state-space REST / RAD-REST model for time-varying animal density
#'
#' Fits a state-space version of the REST or RAD-REST model to the period-by-station
#' data prepared by \code{\link{format_ssm_data}}, and estimates the density of
#' the target species in every period (for example every month), its growth
#' rate between periods and, for surveys spanning more than one year, the
#' seasonal variation in the detection rate. Staying times, the activity level
#' and (RAD-REST) the number of passes per video can be estimated globally or
#' separately for the levels of a grouping variable.
#'
#' @details
#' \strong{State process.} The log density of each group (the groups are given
#' by the \code{group} column of \code{\link{format_ssm_data}}; one group if
#' none) follows a random walk over the periods: with \code{rw_order = 1} each
#' change in log density is an independent increment with standard deviation
#' \code{sigma_proc}; with \code{rw_order = 2} the growth rate itself follows a
#' random walk, which gives a smoother, locally linear trend.
#' \code{sigma_proc} is shared by the groups. The growth rate reported in
#' \code{summary_growth} is \eqn{\kappa_t = \log D_t - \log D_{t-1}}, the
#' change in log density from the previous period.
#'
#' \strong{Observation process.} The expected number of detections of station
#' \eqn{i} in period \eqn{t} is
#' \deqn{E[N_{it}] = D_{g(i),t} \, S \, T_{it} \, a / \bar{s} \; (/ \bar{p}) \; \exp(\rho_{m(t)} + u_i),}
#' where \eqn{S} is the focal area (km\eqn{^2}), \eqn{T_{it}} the effort
#' (seconds), \eqn{a} the activity level, \eqn{\bar{s}} the mean staying time
#' (seconds), \eqn{\bar{p}} the mean number of passes per video (RAD-REST only),
#' \eqn{\rho_m} the seasonal effect of the season the period belongs to
#' (\code{seasonal}) and \eqn{u_i} the station effect (\code{station_effect}).
#' The seasonal effects sum to zero over the seasons of the year and are shared
#' across years: they describe the periodic variation in the detection rate
#' (through movement, range use or behaviour), so that the density trend
#' \eqn{D_{g,t}} is free of seasonality. The counts follow a negative binomial
#' distribution (\code{obs_family = "negbin"}, with extra variation between
#' station-periods) or a Poisson distribution. The station effects are centred
#' within each group, so that \eqn{D_{g,t}} is the density of a typical station
#' of the group (the geometric mean over its stations); the arithmetic mean over
#' the stations is larger by about \eqn{\exp(\sigma_u^2 / 2)}, where
#' \eqn{\sigma_u} is \code{sigma_station}.
#'
#' \strong{MCMC.} The random walk and the random effects are parameterised in
#' non-centred form (standard normal deviates scaled by their standard
#' deviation), and the states of each group together with \code{sigma_proc},
#' the seasonal effects with \code{sigma_season}, the staying time parameters
#' and the pass-model parameters are each updated by an automated factor slice
#' sampler (nimble's \code{AF_slice}); a further block updates the levels of the
#' group trends jointly with the parameters that scale the expected counts of
#' every station-period (\code{beta_stay} and, for RAD-REST, \code{cutpoint[1]}).
#' The other parameters use nimble's default samplers. Check \code{Rhat} in the
#' output: the states of a long series may need more iterations than the
#' defaults.
#'
#' \strong{Grouping of the auxiliary parameters.} \code{stay_group},
#' \code{activity_group} and \code{enter_group} select the unit in which the
#' mean staying time, the activity level and the mean number of passes are
#' estimated: \code{NULL} for one value for the whole survey, or one of
#' \code{"Period"}, \code{"Year"}, \code{"Month"}, \code{"Season"} or the
#' group column of the data. Group-specific staying time scales and pass
#' parameters are given hierarchical priors (random effects around a common
#' value), so that levels with few records are pulled towards the overall
#' estimate. The activity level is estimated by kernel density estimation
#' (\code{\link[activity]{fitact}}) for each level separately and used as a
#' fixed quantity; levels with fewer than 20 independent detections use the
#' pooled estimate (with a warning).
#'
#' @param ssm_data An object of class \code{"ctrest_ssm_data"} returned by
#'   \code{\link{format_ssm_data}}.
#' @param focal_area Positive numeric. Size of the focal area in square metres.
#' @param stay_family Distribution of the staying time: \code{"lognormal"}
#'   (default), \code{"gamma"}, \code{"weibull"} or \code{"exponential"}.
#' @param stay_group,activity_group,enter_group Grouping of the mean staying
#'   time, the activity level and (RAD-REST) the mean number of passes:
#'   \code{NULL} (one value for the whole survey) or a column name among
#'   \code{"Period"}, \code{"Year"}, \code{"Month"}, \code{"Season"} and the
#'   group column of \code{ssm_data}. \code{enter_group} is used by RAD-REST only.
#' @param seasonal Logical. Include the seasonal effects on the detection rate?
#'   The default (\code{NULL}) includes them when the survey covers more than
#'   one year (more periods than seasons), the condition under which they can be
#'   separated from the density trend.
#' @param rw_order Order of the random walk on the log density: \code{1}
#'   (default) or \code{2} (random walk on the growth rate).
#' @param station_effect Logical. Include station-level random effects
#'   (spatial heterogeneity of the density around the group trend)? Default
#'   \code{TRUE}.
#' @param obs_family Distribution of the counts: \code{"negbin"} (default) or
#'   \code{"poisson"}.
#' @param bw_adj Bandwidth adjustment of the kernel activity estimate (see
#'   \code{\link{bayes_rest}}). Default 1.
#' @param iter,warmup,chains,thin MCMC settings: total iterations per chain,
#'   burn-in, number of parallel chains and thinning interval.
#'
#' @return A list of class \code{"ResultSSM"} with components
#' \describe{
#'   \item{\code{summary_density}}{Posterior summary of the density
#'     (individuals / km\eqn{^2}) in each period (and group): \code{Period},
#'     \code{Start}, \code{Year}, \code{Month}, \code{Season}, the group column,
#'     \code{mean}, \code{sd}, \code{2.5\%}, \code{50\%}, \code{97.5\%},
#'     \code{Rhat}, \code{n.eff}.}
#'   \item{\code{summary_growth}}{Posterior summary of the growth rate
#'     (change in log density from the previous period).}
#'   \item{\code{summary_seasonal}}{Posterior summary of the seasonal effects
#'     \eqn{\rho} (log scale; \code{NULL} when \code{seasonal} is \code{FALSE}).}
#'   \item{\code{summary_params}}{Posterior summary of the other parameters:
#'     \code{mean_stay} (seconds) and, for RAD-REST, \code{mean_pass} for each
#'     level of their grouping, and the standard deviations and dispersion
#'     parameters.}
#'   \item{\code{summary_activity}}{The activity level used for each level of
#'     \code{activity_group} with the number of detections it is based on.}
#'   \item{\code{summary_station}}{Posterior summary of the station effects
#'     (log scale, centred within each group; \code{NULL} when
#'     \code{station_effect} is \code{FALSE}).}
#'   \item{\code{WAIC}}{The WAIC of the model.}
#'   \item{\code{samples}}{A \code{coda::mcmc.list} of the posterior samples.}
#'   \item{\code{tidy_samples}}{The samples in long format.}
#'   \item{\code{periods}, \code{species}, \code{model}, \code{stay_family},
#'     \code{obs_family}, \code{rw_order}, \code{seasonal}, \code{group},
#'     \code{stay_group}, \code{activity_group}, \code{enter_group}}{The data and
#'     settings used.}
#' }
#'
#' @seealso \code{\link{format_ssm_data}} to prepare the data,
#'   \code{\link{print.ResultSSM}} and \code{\link{plot.ResultSSM}} to display
#'   the results, \code{\link{bayes_rest}} for the model without temporal
#'   variation.
#' @export
#' @import nimble parallel MCMCvis
#' @importFrom stats median quantile sd var runif rnorm qlogis
#' @examples
#' \dontrun{
#' ssm_data <- format_ssm_data(
#'   detection_data = ssm_detection_data,
#'   station_data   = ssm_station_data,
#'   target_species = "SP01",
#'   model          = "RAD-REST",
#'   col_name_term  = "Term",
#'   group          = "City"
#' )
#' result <- bayes_rest_ssm(
#'   ssm_data       = ssm_data,
#'   focal_area     = 2.5,
#'   stay_family    = "lognormal",
#'   stay_group     = "Season",
#'   activity_group = "Season",
#'   rw_order       = 2,
#'   iter = 5000, warmup = 1000, chains = 3, thin = 2
#' )
#' print(result)
#' plot(result)
#' plot(result, what = "seasonal")
#' }
bayes_rest_ssm <- function(ssm_data,
                           focal_area,
                           stay_family    = c("lognormal", "gamma", "weibull", "exponential"),
                           stay_group     = NULL,
                           activity_group = NULL,
                           enter_group    = NULL,
                           seasonal       = NULL,
                           rw_order       = 1,
                           station_effect = TRUE,
                           obs_family     = c("negbin", "poisson"),
                           bw_adj         = 1.0,
                           iter           = 5000,
                           warmup         = 1000,
                           chains         = 3,
                           thin           = 2) {

  # ---- Input checks ----------------------------------------------------------

  stay_family <- match.arg(stay_family)
  obs_family  <- match.arg(obs_family)
  if (!inherits(ssm_data, "ctrest_ssm_data"))
    stop("`ssm_data` must be an object returned by format_ssm_data().", call. = FALSE)
  if (!is.numeric(focal_area) || length(focal_area) != 1 || !is.finite(focal_area) || focal_area <= 0)
    stop("`focal_area` must be a positive number (square metres).", call. = FALSE)
  if (!is.numeric(rw_order) || length(rw_order) != 1 || !rw_order %in% c(1, 2))
    stop("`rw_order` must be 1 or 2.", call. = FALSE)
  rw_order <- as.integer(rw_order)
  if (!is.logical(station_effect) || length(station_effect) != 1 || is.na(station_effect))
    stop("`station_effect` must be TRUE or FALSE.", call. = FALSE)
  if (!is.null(seasonal) && (!is.logical(seasonal) || length(seasonal) != 1 || is.na(seasonal)))
    stop("`seasonal` must be TRUE, FALSE or NULL.", call. = FALSE)
  if (!is.numeric(bw_adj) || length(bw_adj) != 1 || !is.finite(bw_adj) || bw_adj <= 0)
    stop("`bw_adj` must be a positive number.", call. = FALSE)
  for (nm in c("iter", "warmup", "chains", "thin")) {
    v <- get(nm)
    if (!is.numeric(v) || length(v) != 1 || !is.finite(v) || v < 1)
      stop(sprintf("`%s` must be a positive integer.", nm), call. = FALSE)
  }
  if (warmup >= iter) stop("`warmup` must be less than `iter`.", call. = FALSE)

  model  <- ssm_data$model
  is_rad <- model == "RAD-REST"
  if (!is.null(enter_group) && !is_rad)
    stop("`enter_group` applies to RAD-REST only (ssm_data was formatted for REST).", call. = FALSE)

  count    <- as.data.frame(ssm_data$count)
  stay_df  <- as.data.frame(ssm_data$stay)
  act_df   <- as.data.frame(ssm_data$activity)
  periods  <- as.data.frame(ssm_data$periods)
  N_obs    <- nrow(count)
  N_period <- nrow(periods)
  if (N_period < 3)
    stop("At least 3 periods are needed for the state-space model.", call. = FALSE)
  if (N_obs == 0) stop("`ssm_data$count` has no rows.", call. = FALSE)

  stations   <- as.character(ssm_data$stations$Station)
  N_station  <- length(stations)
  station_id <- match(count$Station, stations)
  period_id  <- as.integer(count$Period)
  if (anyNA(station_id) || anyNA(period_id))
    stop("`ssm_data$count` refers to stations or periods that are not in `ssm_data`.", call. = FALSE)

  # ---- Groups with their own density trend -----------------------------------

  group_var <- ssm_data$group
  if (!is.null(group_var)) {
    group_levels <- sort(unique(as.character(ssm_data$stations[[group_var]])))
    group_id     <- match(as.character(count[[group_var]]), group_levels)
    if (anyNA(group_id))
      stop(sprintf("The group column '%s' of `ssm_data$count` has missing values.", group_var), call. = FALSE)
  } else {
    group_levels <- NULL
    group_id     <- rep(1L, N_obs)
  }
  N_group <- max(1L, length(group_levels))

  # ---- Seasonal effects --------------------------------------------------------

  N_season  <- as.integer(ssm_data$n_season)
  season_id <- as.integer(count$Season)
  if (is.null(seasonal)) {
    seasonal <- N_period > N_season && N_season > 1
  } else if (seasonal && N_season < 2) {
    warning("Periods of 12 months have a single season: `seasonal` is set to FALSE.", call. = FALSE)
    seasonal <- FALSE
  } else if (seasonal && N_period <= N_season) {
    warning(paste0("The survey does not cover more than one year (", N_period, " periods, ", N_season,
                   " seasons): the seasonal effects cannot be separated from the density trend ",
                   "and are identified by their priors only."), call. = FALSE)
  }

  # ---- Grouping of the staying time, activity and pass parameters -------------

  stay_g  <- .ssm_grouping(ssm_data, stay_group,     "stay_group",     count, stay_df)
  act_g   <- .ssm_grouping(ssm_data, activity_group, "activity_group", count, act_df)
  enter_g <- if (is_rad) .ssm_grouping(ssm_data, enter_group, "enter_group", count, count) else
    .ssm_grouping(ssm_data, NULL, "enter_group", count, count)
  N_stay_group  <- length(stay_g$levels)
  N_enter_group <- length(enter_g$levels)

  # ---- Activity level (kernel estimate, fixed) -----------------------------------

  min_act_n  <- 20L
  act_times  <- act_df$time
  if (length(act_times) < min_act_n)
    stop(sprintf("Only %d independent detections are available for the activity level (at least %d are needed).",
                 length(act_times), min_act_n), call. = FALSE)
  pooled_act <- .ssm_fitact(act_times, bw_adj)
  n_act      <- tabulate(act_g$df_idx, nbins = length(act_g$levels))
  act_vals   <- numeric(length(act_g$levels))
  act_source <- character(length(act_g$levels))
  for (k in seq_along(act_g$levels)) {
    if (n_act[k] >= min_act_n) {
      act_vals[k]   <- .ssm_fitact(act_times[act_g$df_idx == k], bw_adj)
      act_source[k] <- "estimated"
    } else {
      act_vals[k]   <- pooled_act
      act_source[k] <- "pooled"
    }
  }
  if (any(act_source == "pooled") && length(act_g$levels) > 1)
    warning(sprintf("The activity level of %d level(s) of `activity_group` with fewer than %d independent detections uses the pooled estimate (%s).",
                    sum(act_source == "pooled"), min_act_n,
                    paste(act_g$labels[act_source == "pooled"], collapse = ", ")), call. = FALSE)
  summary_activity <- data.frame(
    level = act_g$labels, n_detections = n_act, activity_proportion = act_vals, source = act_source,
    stringsAsFactors = FALSE
  )
  names(summary_activity)[1] <- if (is.null(act_g$var)) "level" else act_g$var
  log_act <- log(act_vals)

  # ---- Staying time data ---------------------------------------------------------

  stay_raw <- as.numeric(stay_df$Stay)
  censored <- as.integer(stay_df$Cens)
  N_stay   <- length(stay_raw)
  if (N_stay == 0) stop("`ssm_data$stay` has no rows.", call. = FALSE)
  if (any(stay_raw <= 0) || anyNA(stay_raw) || anyNA(censored))
    stop("The staying times must be positive and the censoring indicators 0 or 1.", call. = FALSE)
  if (all(censored == 1)) stop("All staying times are censored.", call. = FALSE)
  c_time <- stay_raw
  c_time[censored == 0] <- c_time[censored == 0] + 1          # dinterval: observed stay < c_time
  stay_nimble <- stay_raw
  stay_nimble[censored == 1] <- NA                            # censored stays are latent (> c_time)
  has_shape <- as.integer(stay_family != "exponential")

  # ---- Counts and effort -----------------------------------------------------------

  S          <- focal_area * 1e-6                             # m2 -> km2
  effort_sec <- as.numeric(count$Effort) * 86400
  if (any(!is.finite(effort_sec)) || any(effort_sec <= 0))
    stop("All rows of `ssm_data$count` must have a positive effort.", call. = FALSE)
  log_offset <- log(S) + log(effort_sec) + log_act[act_g$count_idx]
  count_vec  <- if (is_rad) as.integer(round(count$N)) else as.integer(round(count$Y))
  if (anyNA(count_vec) || any(count_vec < 0))
    stop("The counts of `ssm_data$count` must be non-negative integers.", call. = FALSE)

  # ---- Pass counts per video (RAD-REST): one unit per station x enter group ------------

  if (is_rad) {
    y_cols <- grep("^y_\\d+$", names(count), value = TRUE)
    y_cols <- y_cols[order(as.integer(sub("^y_", "", y_cols)))]
    G      <- length(y_cols)
    if (G < 2)
      stop("RAD-REST needs at least two pass classes (columns y_0 and y_1) in `ssm_data$count`.", call. = FALSE)
    y_all     <- as.matrix(count[, y_cols, drop = FALSE])
    unit_key  <- paste(station_id, enter_g$count_idx)
    y_unit    <- rowsum(y_all, group = unit_key, reorder = FALSE)
    unit_grp  <- enter_g$count_idx[match(rownames(y_unit), unit_key)]
    N_judge   <- as.integer(rowSums(y_unit))
    keep_unit <- N_judge > 0
    y_unit    <- y_unit[keep_unit, , drop = FALSE]
    unit_grp  <- unit_grp[keep_unit]
    N_judge   <- N_judge[keep_unit]
    N_enter   <- nrow(y_unit)
    if (N_enter == 0) stop("No judged video (y_0, y_1, ... are all 0).", call. = FALSE)
    rownames(y_unit) <- NULL
    emp_pass <- sum(colSums(y_unit) * (0:(G - 1))) / sum(y_unit)
  } else {
    G <- 2L; N_enter <- 0L; y_unit <- NULL; unit_grp <- integer(0); N_judge <- integer(0)
    emp_pass <- 1
  }

  # ---- NIMBLE model ----------------------------------------------------------------

  code <- nimble::nimbleCode({

    ## 1. Staying time (right-censored) -----------------------------------------
    for (j in 1:N_stay) {
      censored[j] ~ dinterval(stay[j], c_time[j])
      if (stay_family == "exponential") {
        stay[j] ~ dexp(rate = 1 / scale_stay[stay_grp_stay[j]])
        loglike_stay[j] <- (1 - step(censored[j] - 0.5)) *
          dexp(stay[j], rate = 1 / scale_stay[stay_grp_stay[j]], log = 1) +
          step(censored[j] - 0.5) * log(1 - pexp(c_time[j], rate = 1 / scale_stay[stay_grp_stay[j]]))
      }
      if (stay_family == "gamma") {
        stay[j] ~ dgamma(shape = theta_stay, rate = 1 / scale_stay[stay_grp_stay[j]])
        loglike_stay[j] <- (1 - step(censored[j] - 0.5)) *
          dgamma(stay[j], shape = theta_stay, rate = 1 / scale_stay[stay_grp_stay[j]], log = 1) +
          step(censored[j] - 0.5) * log(1 - pgamma(c_time[j], shape = theta_stay, rate = 1 / scale_stay[stay_grp_stay[j]]))
      }
      if (stay_family == "lognormal") {
        stay[j] ~ dlnorm(meanlog = log_scale_stay[stay_grp_stay[j]], sdlog = theta_stay)
        loglike_stay[j] <- (1 - step(censored[j] - 0.5)) *
          dlnorm(stay[j], meanlog = log_scale_stay[stay_grp_stay[j]], sdlog = theta_stay, log = 1) +
          step(censored[j] - 0.5) * log(1 - plnorm(c_time[j], meanlog = log_scale_stay[stay_grp_stay[j]], sdlog = theta_stay))
      }
      if (stay_family == "weibull") {
        stay[j] ~ dweibull(shape = theta_stay, scale = scale_stay[stay_grp_stay[j]])
        loglike_stay[j] <- (1 - step(censored[j] - 0.5)) *
          dweibull(stay[j], shape = theta_stay, scale = scale_stay[stay_grp_stay[j]], log = 1) +
          step(censored[j] - 0.5) * log(1 - pweibull(c_time[j], shape = theta_stay, scale = scale_stay[stay_grp_stay[j]]))
      }
    }
    for (k in 1:N_stay_group) {
      if (N_stay_group == 1) {
        log_scale_stay[k] <- beta_stay
      } else {
        z_stay[k] ~ dnorm(0, 1)                      # non-centred random effect
        re_stay[k] <- sigma_stay_group * z_stay[k]
        log_scale_stay[k] <- beta_stay + re_stay[k]
      }
      scale_stay[k] <- exp(log_scale_stay[k])
      if (stay_family == "exponential") { mean_stay[k] <- scale_stay[k] }
      if (stay_family == "gamma")       { mean_stay[k] <- theta_stay * scale_stay[k] }
      if (stay_family == "lognormal")   { mean_stay[k] <- exp(log_scale_stay[k] + theta_stay^2 / 2) }
      if (stay_family == "weibull")     { mean_stay[k] <- exp(log_scale_stay[k] + lgamma(1 + 1 / theta_stay)) }
    }
    beta_stay ~ dnorm(0, sd = 5)
    if (has_shape == 1) { theta_stay ~ dgamma(1, 1) }
    if (N_stay_group > 1) { sigma_stay_group ~ T(dnorm(0, sd = 1), 0, ) }

    ## 2. Number of passes per video (RAD-REST): cumulative logit + Dirichlet-multinomial ----
    if (model_rad == 1) {
      cutpoint[1] ~ dnorm(0, sd = 3)
      if (G > 2) {
        for (g in 2:(G - 1)) {
          delta[g - 1] ~ dgamma(1, 1)
          cutpoint[g] <- cutpoint[g - 1] + delta[g - 1]
        }
      }
      theta_enter ~ dgamma(2, 0.1)
      for (k in 1:N_enter_group) {
        if (N_enter_group == 1) {
          eta_enter[k] <- 0
        } else {
          z_enter[k] ~ dnorm(0, 1)                   # non-centred random effect
          eta_enter[k] <- sigma_enter * z_enter[k]
        }
        for (g in 1:(G - 1)) {
          cum_p[k, g] <- ilogit(cutpoint[g] - eta_enter[k])
        }
        p_expected[k, 1] <- cum_p[k, 1]
        if (G > 2) {
          for (g in 2:(G - 1)) {
            p_expected[k, g] <- cum_p[k, g] - cum_p[k, g - 1]
          }
        }
        p_expected[k, G] <- 1 - cum_p[k, G - 1]
        mean_pass_raw[k] <- sum(p_expected[k, 2:G] * (1:(G - 1)))
        mean_pass[k] <- max(mean_pass_raw[k], 0.001)
      }
      if (N_enter_group > 1) { sigma_enter ~ T(dnorm(0, sd = 1), 0, ) }
      for (m in 1:N_enter) {
        for (g in 1:G) {
          alpha_Dirichlet[m, g] <- theta_enter * p_expected[enter_grp_unit[m], g]
        }
        y[m, 1:G] ~ ddirchmulti(alpha_Dirichlet[m, 1:G], N_judge[m])
        loglike_y[m] <- ddirchmulti(y[m, 1:G], alpha_Dirichlet[m, 1:G], N_judge[m], log = TRUE)
      }
    } else {
      for (k in 1:N_enter_group) { mean_pass[k] <- 1 }
    }

    ## 3. State process: random walk of the log density of each group ------------------
    ## (non-centred: standard normal increments z_proc scaled by sigma_proc, so that the
    ## scale parameter and the states are a priori independent and mix well)
    for (g in 1:N_group) {
      log_D[g, 1] ~ dnorm(0, sd = 5)
      if (rw_order == 1) {
        for (t in 2:N_period) {
          z_proc[g, t] ~ dnorm(0, 1)
          kappa[g, t] <- sigma_proc * z_proc[g, t]
        }
      } else {
        kappa[g, 2] ~ dnorm(0, sd = 1)
        for (t in 3:N_period) {
          z_proc[g, t] ~ dnorm(0, 1)
          kappa[g, t] <- kappa[g, t - 1] + sigma_proc * z_proc[g, t]
        }
      }
      for (t in 2:N_period) { log_D[g, t] <- log_D[g, t - 1] + kappa[g, t] }
      for (t in 1:N_period) { D[g, t] <- exp(log_D[g, t]) }
    }
    sigma_proc ~ T(dnorm(0, sd = 1), 0, )

    ## 4. Seasonal effects on the detection rate (sum to zero over the year) --------------
    if (seasonal == 1) {
      for (s in 1:N_season) {
        z_season[s] ~ dnorm(0, 1)
        rho_raw[s] <- sigma_season * z_season[s]
      }
      for (s in 1:N_season) { rho[s] <- rho_raw[s] - mean(rho_raw[1:N_season]) }
      sigma_season ~ T(dnorm(0, sd = 1), 0, )
    } else {
      for (s in 1:N_season) { rho[s] <- 0 }
    }

    ## 5. Station effects, centred within each group: the level of a group's trend is then
    ##    the density of a typical station of the group and does not trade off against the
    ##    mean of the station effects (which would slow down the mixing of the states) -----
    if (station_effect == 1) {
      for (i in 1:N_station) { u_raw[i] ~ dnorm(0, sd = sigma_station) }
      for (g in 1:N_group) { u_bar[g] <- inprod(Gmean[g, 1:N_station], u_raw[1:N_station]) }
      for (i in 1:N_station) { u[i] <- u_raw[i] - u_bar[station_group[i]] }
      sigma_station ~ T(dnorm(0, sd = 1), 0, )
    } else {
      for (i in 1:N_station) { u[i] <- 0 }
    }

    ## 6. Observation model: REST / RAD-REST formula ------------------------------------
    if (negbin == 1) { theta_obs ~ dgamma(1, 0.1) }
    for (r in 1:N_obs) {
      log_mu[r] <- log_D[group_id[r], period_id[r]] + log_offset[r] -
        log(mean_stay[stay_grp[r]]) - log(mean_pass[enter_grp[r]]) +
        rho[season_id[r]] + u[station_id[r]]
      mu[r] <- exp(log_mu[r])
      if (negbin == 1) {
        count[r] ~ dnegbin(prob = theta_obs / (theta_obs + mu[r]), size = theta_obs)
        loglike_obs[r] <- dnbinom(count[r], size = theta_obs, prob = theta_obs / (theta_obs + mu[r]), log = 1)
      } else {
        count[r] ~ dpois(mu[r])
        loglike_obs[r] <- dpois(count[r], mu[r], log = 1)
      }
    }
  })

  # ---- Data and constants --------------------------------------------------------------

  # group of each station and the matrix that averages the station effects within each group
  station_group <- if (!is.null(group_var)) {
    match(as.character(ssm_data$stations[[group_var]]), group_levels)
  } else {
    rep(1L, N_station)
  }
  if (anyNA(station_group))
    stop(sprintf("The group column '%s' of `ssm_data$stations` has missing values.", group_var), call. = FALSE)
  Gmean <- matrix(0, N_group, N_station)
  for (g in seq_len(N_group)) {
    in_g <- which(station_group == g)
    Gmean[g, in_g] <- 1 / length(in_g)
  }

  data_list <- list(stay = stay_nimble, censored = censored, count = count_vec)
  constants <- list(
    N_stay = N_stay, N_obs = N_obs, N_station = N_station, N_period = N_period,
    N_group = N_group, N_season = N_season, N_stay_group = N_stay_group, N_enter_group = N_enter_group,
    stay_family = stay_family, has_shape = has_shape, model_rad = as.integer(is_rad),
    rw_order = rw_order, seasonal = as.integer(seasonal), station_effect = as.integer(station_effect),
    negbin = as.integer(obs_family == "negbin"),
    c_time = c_time, stay_grp_stay = stay_g$df_idx,
    group_id = group_id, period_id = period_id, season_id = season_id, station_id = station_id,
    log_offset = log_offset, stay_grp = stay_g$count_idx, enter_grp = enter_g$count_idx,
    station_group = station_group, Gmean = Gmean
  )
  if (is_rad) {
    data_list$y <- y_unit
    constants$G <- G
    constants$N_enter <- N_enter
    constants$N_judge <- N_judge
    constants$enter_grp_unit <- unit_grp
  }

  # ---- Initial values ----------------------------------------------------------------------

  crude_D <- sum(count_vec) * mean(stay_raw) * emp_pass / (S * sum(effort_sec) * exp(mean(log_act)))
  log_D0  <- log(max(crude_D, 1e-3))
  mean_obs_stay <- mean(stay_raw[censored == 0])
  if (is_rad) {
    cum_emp <- cumsum(colSums(y_unit))[1:(G - 1)] / sum(y_unit)
    cum_emp <- pmin(pmax(cum_emp, 0.02), 0.98)
    cut_emp <- stats::qlogis(cum_emp)
  }

  inits_f <- function() {
    ini <- list(
      beta_stay  = log(max(mean_obs_stay, 0.1)) + stats::rnorm(1, 0, 0.1),
      stay       = ifelse(censored == 0, NA_real_, c_time + stats::runif(N_stay, 0.1, 2.0)),
      log_D      = matrix(log_D0 + stats::rnorm(N_group, 0, 0.1), N_group, N_period),
      z_proc     = matrix(stats::rnorm(N_group * N_period, 0, 0.1), N_group, N_period),
      sigma_proc = stats::runif(1, 0.02, 0.1)
    )
    if (rw_order == 2)     ini$kappa <- matrix(stats::rnorm(N_group, 0, 0.01), N_group, N_period)
    if (has_shape == 1)    ini$theta_stay <- stats::runif(1, 0.8, 1.2)
    if (N_stay_group > 1) {
      ini$z_stay           <- stats::rnorm(N_stay_group, 0, 0.1)
      ini$sigma_stay_group <- stats::runif(1, 0.1, 0.3)
    }
    if (seasonal) {
      ini$z_season     <- stats::rnorm(N_season, 0, 0.1)
      ini$sigma_season <- stats::runif(1, 0.1, 0.4)
    }
    if (station_effect) {
      ini$u_raw         <- stats::rnorm(N_station, 0, 0.1)
      ini$sigma_station <- stats::runif(1, 0.2, 0.6)
    }
    if (obs_family == "negbin") ini$theta_obs <- stats::runif(1, 2, 10)
    if (is_rad) {
      cut_init <- rep(NA_real_, G - 1)
      cut_init[1] <- cut_emp[1] + stats::rnorm(1, 0, 0.1)
      ini$cutpoint    <- cut_init
      if (G > 2) ini$delta <- pmax(diff(cut_emp), 0.1)
      ini$theta_enter <- stats::runif(1, 5, 20)
      if (N_enter_group > 1) {
        ini$z_enter     <- stats::rnorm(N_enter_group, 0, 0.1)
        ini$sigma_enter <- stats::runif(1, 0.1, 0.3)
      }
    }
    ini
  }

  # ---- Monitors ------------------------------------------------------------------------------

  ll_names <- c("loglike_obs", "loglike_stay", if (is_rad) "loglike_y")
  params <- c("D", "kappa", "mean_stay", "beta_stay", "sigma_proc")
  if (has_shape == 1)         params <- c(params, "theta_stay")
  if (N_stay_group > 1)       params <- c(params, "sigma_stay_group")
  if (seasonal)               params <- c(params, "rho", "sigma_season")
  if (station_effect)         params <- c(params, "u", "sigma_station")
  if (obs_family == "negbin") params <- c(params, "theta_obs")
  if (is_rad) {
    params <- c(params, "mean_pass", "theta_enter", "cutpoint")
    if (N_enter_group > 1) params <- c(params, "sigma_enter")
  }
  params_monitor <- c(params, ll_names)

  # ---- Parallel MCMC -------------------------------------------------------------------------

  # Block samplers (automated factor slice sampler) for the strongly correlated parameters: the
  # random-walk states of each group, the seasonal effects and the cutpoints of the pass model.
  # Univariate samplers mix very slowly along a smooth latent trend.
  # The scale parameters are sampled together with the states they scale (one block per group, the
  # shared sigma_proc appearing in each of them), which lets the sampler move along the ridge
  # between a smooth trend with a small sigma and a wiggly trend with a large one.
  block_targets <- lapply(seq_len(N_group), function(g) {
    if (rw_order == 1) c(sprintf("log_D[%d, 1]", g), sprintf("z_proc[%d, 2:%d]", g, N_period), "sigma_proc") else
      c(sprintf("log_D[%d, 1]", g), sprintf("kappa[%d, 2]", g), sprintf("z_proc[%d, 3:%d]", g, N_period), "sigma_proc")
  })
  if (seasonal) block_targets <- c(block_targets, list(c(sprintf("z_season[1:%d]", N_season), "sigma_season")))
  block_targets <- c(block_targets, list(c(              # staying time: scale and shape are correlated
    "beta_stay", if (has_shape == 1) "theta_stay",
    if (N_stay_group > 1) c(sprintf("z_stay[1:%d]", N_stay_group), "sigma_stay_group")
  )))
  if (is_rad) {
    block_targets <- c(block_targets, list(c(
      "cutpoint[1]",
      if (G > 2) sprintf("delta[1:%d]", G - 2),
      if (N_enter_group > 1) c(sprintf("z_enter[1:%d]", N_enter_group), "sigma_enter")
    )))
  }

  # level block: the levels of the group trends and the parameters that scale the expected counts of
  # every station-period (mean staying time through beta_stay, mean number of passes through
  # cutpoint[1]) are correlated a posteriori; sampling them jointly moves along that ridge (a node may
  # belong to several block samplers)
  block_targets <- c(block_targets, list(c(sprintf("log_D[%d, 1]", seq_len(N_group)), "beta_stay",
                                           if (is_rad) "cutpoint[1]")))

  run_MCMC_SSM <- function(info, data, constants, code, params, ni, nt, nb, block_targets) {
    worker_dir <- file.path(tempdir(), paste0("nimble_worker_", Sys.getpid()))
    dir.create(worker_dir, showWarnings = FALSE)
    myModel  <- nimble::nimbleModel(code = code, data = data, constants = constants, inits = info$inits)
    CmyModel <- nimble::compileNimble(myModel, dirName = worker_dir)
    cfg      <- nimble::configureMCMC(myModel, monitors = params)
    stoch    <- myModel$getNodeNames(stochOnly = TRUE, includeData = FALSE)
    blocks   <- lapply(block_targets, function(tg) {
      nodes <- myModel$expandNodeNames(tg)
      nodes[nodes %in% stoch]
    })
    blocks <- blocks[lengths(blocks) > 1]
    # remove the default samplers of all block nodes first: removeSamplers() also removes block
    # samplers that share a node (sigma_proc belongs to the block of every group)
    if (length(blocks) > 0) cfg$removeSamplers(unique(unlist(blocks)))
    for (nodes in blocks) cfg$addSampler(target = nodes, type = "AF_slice")
    myMCMC   <- nimble::buildMCMC(cfg)
    CmyMCMC  <- nimble::compileNimble(myMCMC, project = myModel, dirName = worker_dir)
    nimble::runMCMC(CmyMCMC, niter = ni, nburnin = nb, thin = nt, nchains = 1,
                    setSeed = info$seed, samplesAsCodaMCMC = TRUE)
  }

  nc <- as.integer(chains)
  per_chain_info <- lapply(seq_len(nc), function(i) list(seed = sample.int(9999L, 1L), inits = inits_f()))

  cat(sprintf("Running MCMC sampling for the state-space %s model (%d period(s), %d station(s)). Please wait...\n",
              model, N_period, N_station))

  this_cluster <- parallel::makeCluster(nc)
  on.exit(try(parallel::stopCluster(this_cluster), silent = TRUE), add = TRUE)
  parallel::clusterExport(this_cluster, "run_MCMC_SSM", envir = environment())
  parallel::clusterEvalQ(this_cluster, {
    library(nimble)
    ddirchmulti <- nimble::nimbleFunction(
      run = function(x = double(1), alpha = double(1), size = double(0), log = integer(0)) {
        returnType(double(0))
        logProb <- lgamma(size + 1) - sum(lgamma(x + 1)) + lgamma(sum(alpha)) -
          sum(lgamma(alpha)) + sum(lgamma(alpha + x)) - lgamma(sum(alpha) + size)
        if (log) return(logProb) else return(exp(logProb))
      }
    )
    rdirchmulti <- nimble::nimbleFunction(
      run = function(n = integer(0), alpha = double(1), size = double(0)) {
        returnType(double(1))
        if (n != 1) print("rdirchmulti only allows n = 1; using n = 1.")
        p <- rdirch(1, alpha)
        return(rmulti(1, size = size, prob = p))
      }
    )
    suppressMessages(nimble::registerDistributions(list(
      ddirchmulti = list(
        BUGSdist = "ddirchmulti(alpha, size)",
        types    = c("value = double(1)", "alpha = double(1)", "size = double(0)"),
        pqAvail  = FALSE
      )
    )))
  })

  chain_output <- parallel::parLapply(
    cl = this_cluster, X = per_chain_info, fun = run_MCMC_SSM,
    data = data_list, constants = constants, code = code,
    params = params_monitor, ni = iter, nt = thin, nb = warmup, block_targets = block_targets
  )
  parallel::stopCluster(this_cluster)
  on.exit()
  cat("Estimation finished!\n")

  # safety net: the growth rate has no value in the first period (kappa[g, 1] is not a node)
  drop_cols <- grepl("^kappa\\[[0-9]+, *1\\]$", colnames(chain_output[[1]]))
  if (any(drop_cols)) {
    chain_output <- lapply(chain_output, function(ch) {
      m  <- as.matrix(ch)[, !drop_cols, drop = FALSE]
      mc <- attr(ch, "mcpar")
      if (is.null(mc)) coda::mcmc(m) else coda::mcmc(m, start = mc[1], end = mc[2], thin = mc[3])
    })
  }
  samp_check <- do.call(rbind, lapply(chain_output, as.matrix))
  non_finite <- colnames(samp_check)[apply(samp_check, 2L, function(v) any(!is.finite(v)))]
  non_finite <- non_finite[!grepl(paste0("^(", paste(ll_names, collapse = "|"), ")\\["), non_finite)]
  if (length(non_finite) > 0)
    stop("Non-finite posterior samples were produced for: ", paste(utils::head(non_finite, 10), collapse = ", "),
         if (length(non_finite) > 10) sprintf(" (and %d more)", length(non_finite) - 10),
         ". Check the data (e.g. extreme effort or counts) or increase `warmup`.", call. = FALSE)

  # ---- WAIC -------------------------------------------------------------------------------------

  safe_log_mean_exp <- function(x) {
    x <- x[is.finite(x)]
    if (length(x) == 0L) return(NA_real_)
    mx <- max(x)
    mx + log(mean(exp(x - mx)))
  }
  safe_var <- function(x) {
    x <- x[is.finite(x)]
    if (length(x) < 2L) return(NA_real_)
    stats::var(x)
  }
  ll_all   <- do.call(cbind, lapply(ll_names, function(p) MCMCvis::MCMCchains(chain_output, params = p)))
  lppd     <- sum(apply(ll_all, 2L, safe_log_mean_exp), na.rm = TRUE)
  p_waic   <- sum(apply(ll_all, 2L, safe_var), na.rm = TRUE)
  waic_val <- -2 * lppd + 2 * p_waic

  # ---- Posterior summaries -----------------------------------------------------------------------

  smry <- as.data.frame(MCMCvis::MCMCsummary(chain_output, excl = ll_names))
  smry$parameter <- rownames(smry)
  rownames(smry) <- NULL
  stat_cols <- setdiff(names(smry), "parameter")

  period_meta <- function(t) {
    data.frame(Period = periods$Period[t], Start = periods$Start[t], Year = periods$Year[t],
               Month = periods$Month[t], Season = periods$Season[t], stringsAsFactors = FALSE)
  }
  add_group <- function(df, g) {
    if (!is.null(group_var)) df[[group_var]] <- group_levels[g]
    df
  }

  rows_D <- grep("^D\\[", smry$parameter)
  idx_D  <- .ssm_idx(smry$parameter[rows_D])
  summary_density <- cbind(add_group(period_meta(idx_D[, 2]), idx_D[, 1]), smry[rows_D, stat_cols, drop = FALSE])
  summary_density <- summary_density[order(idx_D[, 1], idx_D[, 2]), , drop = FALSE]
  rownames(summary_density) <- NULL

  rows_k <- grep("^kappa\\[", smry$parameter)
  idx_k  <- .ssm_idx(smry$parameter[rows_k])
  summary_growth <- cbind(add_group(period_meta(idx_k[, 2]), idx_k[, 1]), smry[rows_k, stat_cols, drop = FALSE])
  summary_growth <- summary_growth[order(idx_k[, 1], idx_k[, 2]), , drop = FALSE]
  rownames(summary_growth) <- NULL

  summary_seasonal <- NULL
  if (seasonal) {
    rows_r <- grep("^rho\\[", smry$parameter)
    idx_r  <- .ssm_idx(smry$parameter[rows_r])[, 1]
    pm     <- ssm_data$period_months
    months_label <- if (pm == 1) month.abb[idx_r] else
      paste(month.abb[(idx_r - 1) * pm + 1], month.abb[idx_r * pm], sep = "-")
    summary_seasonal <- cbind(data.frame(Season = idx_r, Months = months_label, stringsAsFactors = FALSE),
                              smry[rows_r, stat_cols, drop = FALSE])
    summary_seasonal <- summary_seasonal[order(idx_r), , drop = FALSE]
    rownames(summary_seasonal) <- NULL
  }

  summary_station <- NULL
  if (station_effect) {
    rows_u <- grep("^u\\[", smry$parameter)
    idx_u  <- .ssm_idx(smry$parameter[rows_u])[, 1]
    summary_station <- cbind(data.frame(Station = stations[idx_u], stringsAsFactors = FALSE),
                             smry[rows_u, stat_cols, drop = FALSE])
    summary_station <- summary_station[order(idx_u), , drop = FALSE]
    rownames(summary_station) <- NULL
  }

  level_of <- function(base, labels) {
    # a variable of length 1 may be named without brackets (e.g. "mean_stay")
    rows <- grep(paste0("^", base, "(\\[|$)"), smry$parameter)
    nm   <- smry$parameter[rows]
    idx  <- ifelse(grepl("\\[", nm), .ssm_idx(sub("^[^\\[]*$", "x[1]", nm))[, 1], 1L)
    out  <- cbind(data.frame(parameter = base, level = labels[idx], stringsAsFactors = FALSE),
                  smry[rows, stat_cols, drop = FALSE])
    out[order(idx), , drop = FALSE]
  }
  scalar_names <- c("sigma_proc", "sigma_season", "sigma_station", "theta_obs",
                    "beta_stay", "theta_stay", "sigma_stay_group", "theta_enter", "sigma_enter")
  rows_s <- which(smry$parameter %in% scalar_names | grepl("^cutpoint(\\[|$)", smry$parameter))
  summary_scalar <- cbind(data.frame(parameter = smry$parameter[rows_s], level = "", stringsAsFactors = FALSE),
                          smry[rows_s, stat_cols, drop = FALSE])
  summary_params <- rbind(
    level_of("mean_stay", stay_g$labels),
    if (is_rad) level_of("mean_pass", enter_g$labels),
    summary_scalar
  )
  rownames(summary_params) <- NULL

  # ---- Samples ---------------------------------------------------------------------------------------

  mcmc_list   <- MCMCvis::MCMCchains(chain_output, mcmc.list = TRUE, excl = ll_names)
  samples_mat <- MCMCvis::MCMCchains(chain_output, excl = ll_names)
  tidy_samp   <- data.frame(
    parameter = rep(colnames(samples_mat), each = nrow(samples_mat)),
    value     = as.vector(samples_mat),
    iteration = rep(seq_len(nrow(samples_mat)), times = ncol(samples_mat)),
    stringsAsFactors = FALSE
  )

  structure(
    list(
      summary_density  = summary_density,
      summary_growth   = summary_growth,
      summary_seasonal = summary_seasonal,
      summary_params   = summary_params,
      summary_activity = summary_activity,
      summary_station  = summary_station,
      WAIC             = waic_val,
      samples          = mcmc_list,
      tidy_samples     = tidy_samp,
      periods          = ssm_data$periods,
      species          = ssm_data$species,
      model            = model,
      stay_family      = stay_family,
      obs_family       = obs_family,
      rw_order         = rw_order,
      seasonal         = seasonal,
      n_season         = N_season,
      period_months    = ssm_data$period_months,
      group            = group_var,
      group_levels     = group_levels,
      stay_group       = stay_g$var,
      activity_group   = act_g$var,
      enter_group      = if (is_rad) enter_g$var else NULL,
      station_effect   = station_effect,
      focal_area       = focal_area,
      n_station        = N_station,
      n_obs            = N_obs
    ),
    class = "ResultSSM"
  )
}

# Levels and indices of a grouping variable of the SSM data
#
# `var` is NULL (one level) or one of "Period", "Year", "Month", "Season" and the group column.
# The levels are those found in `count`; `df` (stay or activity records) is mapped to them.
#' @noRd
.ssm_grouping <- function(ssm_data, var, arg, count, df) {
  if (is.null(var)) {
    return(list(var = NULL, levels = "all", labels = "all",
                count_idx = rep(1L, nrow(count)), df_idx = rep(1L, nrow(df))))
  }
  allowed <- c("Period", "Year", "Month", "Season", ssm_data$group)
  if (!is.character(var) || length(var) != 1 || !var %in% allowed)
    stop(sprintf("`%s` must be NULL or one of: %s.", arg, paste(sprintf("\"%s\"", allowed), collapse = ", ")),
         call. = FALSE)
  vals   <- count[[var]]
  levels <- sort(unique(vals))
  labels <- if (var == "Period") {
    as.character(ssm_data$periods$Label[match(levels, ssm_data$periods$Period)])
  } else if (var == "Month") {
    month.abb[as.integer(levels)]
  } else {
    as.character(levels)
  }
  count_idx <- match(vals, levels)
  df_idx    <- match(df[[var]], levels)
  if (anyNA(df_idx))
    stop(sprintf("Some records have a value of '%s' that does not occur in `ssm_data$count`.", var), call. = FALSE)
  list(var = var, levels = levels, labels = labels, count_idx = count_idx, df_idx = df_idx)
}

# Kernel estimate of the activity level (proportion of time active)
#' @noRd
.ssm_fitact <- function(times, bw_adj) {
  fit <- tryCatch(
    activity::fitact(times, bw = bw_adj * activity::bwcalc(times, K = 3), sample = "none"),
    error = function(e) stop("The activity level could not be estimated: ", conditionMessage(e), call. = FALSE)
  )
  unname(fit@act[1])
}

# Indices of node names such as "D[2, 13]" or "u[5]" (one row per name)
#' @noRd
.ssm_idx <- function(nm) {
  if (length(nm) == 0L) return(matrix(integer(0), nrow = 0L, ncol = 1L))
  inside <- sub("^[^\\[]*\\[(.*)\\]$", "\\1", nm)
  parts  <- strsplit(inside, ",")
  n_idx  <- max(lengths(parts))
  out    <- t(vapply(parts, function(p) as.integer(trimws(p))[seq_len(n_idx)], integer(n_idx)))
  if (n_idx == 1L) out <- matrix(out, ncol = 1L)
  out
}
