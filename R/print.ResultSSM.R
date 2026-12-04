#' Print method for ResultSSM objects
#'
#' Displays a formatted summary of the output of \code{\link{bayes_rest_ssm}}:
#' the settings of the model, the density in each period (first rows), the
#' seasonal effects, the mean staying time, the mean number of passes and the
#' activity level, the other parameters and the convergence diagnostics (Rhat).
#' Long tables are truncated to 15 rows; the full tables are stored in the
#' object, as listed in the notes at the end of the output.
#'
#' @param x An object of class \code{"ResultSSM"}, as returned by
#'   \code{\link{bayes_rest_ssm}}.
#' @param ... Additional arguments (currently unused).
#'
#' @return Invisibly returns \code{x}.
#' @seealso \code{\link{plot.ResultSSM}} to plot the density trend, the growth
#'   rate or the seasonal effects.
#' @export
print.ResultSSM <- function(x, ...) {

  per      <- as.data.frame(x$periods)
  n_per    <- nrow(per)
  max_rows <- 15L
  rw_label <- switch(as.character(x$rw_order),
                     "1" = "first-order random walk on log density (RW1)",
                     "2" = "second-order random walk on log density (RW2, random walk on the growth rate)",
                     paste0("RW", x$rw_order))
  grouping_label <- function(v) if (is.null(v)) "one value for the whole survey" else paste("by", v)

  cat("\n=== ctrest: State-space density estimation ===\n")
  cat(sprintf("Species      : %s\n", x$species))
  cat(sprintf("Model        : %s (state-space)\n", x$model))
  cat(sprintf("Counts       : %s\n", if (identical(x$obs_family, "negbin")) "negative binomial" else "Poisson"))
  cat(sprintf("Stay family  : %s (%s)\n", x$stay_family, grouping_label(x$stay_group)))
  cat(sprintf("Activity     : kernel estimate (%s)\n", grouping_label(x$activity_group)))
  if (identical(x$model, "RAD-REST"))
    cat(sprintf("Passes       : cumulative-logit model (%s)\n", grouping_label(x$enter_group)))
  cat(sprintf("Trend        : %s%s\n", rw_label,
              if (!is.null(x$group)) sprintf(", separate for each %s (%d groups)", x$group, length(x$group_levels)) else ""))
  cat(sprintf("Seasonal     : %s\n",
              if (isTRUE(x$seasonal)) sprintf("%d seasonal effects on the detection rate (sum to zero)", x$n_season) else "none"))
  cat(sprintf("Station RE   : %s\n", if (isTRUE(x$station_effect)) "yes" else "no"))
  cat(sprintf("Periods      : %d x %d month(s), %s to %s; %d station(s), %d station-periods\n",
              n_per, x$period_months, per$Label[1], per$Label[n_per], x$n_station, x$n_obs))
  cat(sprintf("WAIC         : %.2f\n", x$WAIC))

  show_table <- function(df, cols, note_name) {
    cols <- intersect(cols, names(df))
    is_num <- vapply(df, is.numeric, logical(1)) & !names(df) %in% c("Period", "Season", "Year", "Month")
    df[is_num] <- lapply(df[is_num], signif, digits = 4)      # display only; the object keeps full precision
    if (nrow(df) > max_rows) {
      print(utils::head(df[, cols, drop = FALSE], max_rows), row.names = FALSE)
      cat(sprintf("  ... [%d more row(s)]. Full table: '%s'.\n", nrow(df) - max_rows, note_name))
    } else {
      print(df[, cols, drop = FALSE], row.names = FALSE)
    }
  }
  stat_cols <- c("mean", "sd", "2.5%", "50%", "97.5%", "Rhat")

  # --- Density -----------------------------------------------------------------

  .section("Density by period (individuals / km2)")
  dens <- as.data.frame(x$summary_density)
  dens$Period <- per$Label[match(dens$Period, per$Period)]
  show_table(dens, c("Period", x$group, stat_cols), "$summary_density")
  cat("  Growth rate (change in log density per period): '$summary_growth'. Plot: plot(x).\n")

  # --- Seasonal effects -----------------------------------------------------------

  if (!is.null(x$summary_seasonal)) {
    .section("Seasonal effects on the detection rate (log scale, sum to zero)")
    show_table(as.data.frame(x$summary_seasonal), c("Season", "Months", stat_cols), "$summary_seasonal")
  }

  # --- Staying time, passes, activity ------------------------------------------------

  .section("Mean staying time (s) and mean number of passes")
  pars <- as.data.frame(x$summary_params)
  aux  <- pars[pars$parameter %in% c("mean_stay", "mean_pass"), , drop = FALSE]
  show_table(aux, c("parameter", "level", stat_cols), "$summary_params")

  .section("Activity level (kernel estimate, fixed)")
  act <- as.data.frame(x$summary_activity)
  print(act, row.names = FALSE)

  # --- Other parameters --------------------------------------------------------------

  .section("Other parameters")
  oth <- pars[!pars$parameter %in% c("mean_stay", "mean_pass"), , drop = FALSE]
  show_table(oth, c("parameter", stat_cols), "$summary_params")
  cat("  sigma_proc: sd of the random walk; sigma_station: sd of the station effects;\n")
  if (isTRUE(x$seasonal)) cat("  sigma_season: sd of the seasonal effects;\n")
  if (identical(x$obs_family, "negbin")) cat("  theta_obs: dispersion of the negative binomial (larger = closer to Poisson).\n")

  # --- Convergence -------------------------------------------------------------------

  .section("Convergence")
  conv <- rbind(
    data.frame(Variable = sprintf("D[%s%s]", if (!is.null(x$group)) paste0(dens[[x$group]], ", ") else "", dens$Period),
               Rhat = dens$Rhat, n.eff = dens[["n.eff"]], stringsAsFactors = FALSE),
    if (!is.null(x$summary_seasonal))
      data.frame(Variable = sprintf("rho[%s]", x$summary_seasonal$Months),
                 Rhat = x$summary_seasonal$Rhat, n.eff = x$summary_seasonal[["n.eff"]], stringsAsFactors = FALSE),
    data.frame(Variable = ifelse(nzchar(pars$level), sprintf("%s[%s]", pars$parameter, pars$level), pars$parameter),
               Rhat = pars$Rhat, n.eff = pars[["n.eff"]], stringsAsFactors = FALSE)
  )
  .check_convergence(conv)

  # --- Notes --------------------------------------------------------------------------

  cat("\nNote: Full MCMC samples : $samples\n")
  cat("      Long-format samples: $tidy_samples\n")
  cat("      Density by period  : $summary_density   (plot(x))\n")
  cat("      Growth rate        : $summary_growth    (plot(x, what = \"growth\"))\n")
  if (!is.null(x$summary_seasonal))
    cat("      Seasonal effects   : $summary_seasonal  (plot(x, what = \"seasonal\"))\n")
  if (!is.null(x$summary_station))
    cat("      Station effects    : $summary_station\n")
  cat("      Trace plots        : MCMCvis::MCMCtrace(x$samples)\n\n")

  invisible(x)
}
