#' Print method for ResultDensity objects
#'
#' Displays a formatted summary of the output of \code{\link{bayes_rest}} or
#' \code{\link{bayes_rest_multi}}: the model comparison (WAIC), the posterior
#' estimates (density, mean staying time and, for RAD-REST, mean number of
#' passes), the convergence diagnostics (Rhat), the station-level and
#' transect-level densities and, when the density model has covariates, the
#' first rows of the density predicted from the covariates
#' (\code{$summary_prediction}; see \code{\link{predict.ResultDensity}}).
#' Long tables are truncated to 15 rows; the full tables are stored in the
#' object, as listed in the notes at the end of the output.
#'
#' @param x An object of class \code{"ResultDensity"}, as returned by
#'   \code{\link{bayes_rest}} or \code{\link{bayes_rest_multi}}.
#' @param ... Additional arguments (currently unused).
#'
#' @return Invisibly returns \code{x}.
#' @seealso \code{\link{predict.ResultDensity}} for density predicted from covariates.
#' @export
print.ResultDensity <- function(x, ...) {
  species_label <- if (!is.null(x$target_species)) paste(x$target_species, collapse = ", ") else "Unknown"
  model_label   <- if (!is.null(x$model))          x$model          else "Unknown"
  family_label  <- if (!is.null(x$stay_family))    x$stay_family    else "Unknown"

  cat("\n=== ctrest: Density estimation ===\n")
  cat(sprintf("Species    : %s\n", species_label))
  cat(sprintf("Model      : %s\n", model_label))
  cat(sprintf("Stay family: %s\n", family_label))

  # --- Model comparison (WAIC) -----------------------------------------------

  .section("Model comparison (WAIC)")
  waic_df <- x$WAIC
  if (is.data.frame(waic_df)) {
    best_row <- which.min(waic_df$WAIC)
    mark     <- rep("", nrow(waic_df))
    mark[best_row] <- "<- best"
    print(cbind(waic_df, Note = mark), row.names = FALSE, right = FALSE)
  } else if (is.numeric(waic_df) && length(waic_df) == 1) {
    cat(sprintf("  WAIC: %.2f\n", waic_df))
  } else {
    cat("  Not available.\n")
  }

  # --- Posterior estimates ----------------------------------------------------

  .section(if (is.data.frame(x$WAIC)) "Posterior estimates (best model)" else "Posterior estimates")
  sr       <- x$summary_result
  max_rows <- 15L
  if (!is.null(sr) && nrow(sr) > 0) {
    if (nrow(sr) > max_rows) {
      print(utils::head(sr, max_rows), row.names = FALSE)
      cat(sprintf(
        "  ... [%d more row(s)]. Use 'print(x$summary_result)' to see all.\n",
        nrow(sr) - max_rows
      ))
    } else {
      print(sr, row.names = FALSE)
    }
  }

  # --- Convergence -----------------------------------------------------------

  .section("Convergence")
  .check_convergence(x$summary_result)

  # --- Station-level density -------------------------------------------------

  if (!is.null(x$summary_station) && nrow(x$summary_station) > 0) {
    .section("Station-level density  [density * exp(camera RE)]")
    ss <- x$summary_station
    if (nrow(ss) > max_rows) {
      print(utils::head(ss, max_rows), row.names = FALSE)
      cat(sprintf("  ... [%d more row(s)]. Full table: '$summary_station'.\n",
                  nrow(ss) - max_rows))
    } else {
      print(ss, row.names = FALSE)
    }
  }

  # --- Transect-level density ------------------------------------------------

  if (!is.null(x$summary_transect) && nrow(x$summary_transect) > 0) {
    .section("Transect-level density  [density * exp(transect RE)]")
    print(x$summary_transect, row.names = FALSE)
  }

  # --- Density predicted from covariates -------------------------------------
  # $summary_prediction is NULL when the density model has no covariates (and no
  # newdata_density was given); predict(x) is then the way to obtain the density
  # of a typical camera and the average density.

  sp_pred <- x$summary_prediction
  if (!is.null(sp_pred) && nrow(sp_pred) > 0) {
    .section("Density predicted from covariates")
    if (inherits(sp_pred, "tbl")) {
      # a tibble: the first max_rows rows, the number of remaining rows and
      # (class "ctrest_prediction") the note explaining the column Type
      print(sp_pred, n = max_rows)
    } else {
      print(utils::head(sp_pred, max_rows), row.names = FALSE)
      if (nrow(sp_pred) > max_rows) {
        cat(sprintf("  ... [%d more row(s)].\n", nrow(sp_pred) - max_rows))
      }
    }
    if (nrow(sp_pred) > max_rows) {
      cat("  Full table: '$summary_prediction'. Other covariate values: predict(x, newdata).\n")
    }
  }

  # --- Notes -----------------------------------------------------------------

  cat("\nNote: Full MCMC samples : $samples\n")
  cat("      Long-format samples: $tidy_samples\n")
  if (!is.null(x$activity_curve)) {
    cat("      Activity curve     : $activity_curve\n")
  }
  if (!is.null(x$summary_station)) {
    cat("      Station densities  : $summary_station\n")
  }
  if (!is.null(x$summary_transect)) {
    cat("      Transect densities : $summary_transect\n")
  }
  if (!is.null(x$summary_prediction)) {
    cat("      Predicted density  : $summary_prediction, predict(x, newdata)\n")
  } else if (!is.null(x$density_model)) {
    cat("      Predicted density  : predict(x)  [typical and average density]\n")
  }
  cat("      Trace plots        : MCMCvis::MCMCtrace(x$samples)\n")
  cat("\n")

  invisible(x)
}
