#' Plot method for ResultSSM objects
#'
#' Plots the posterior median and 95\% credible interval of the density in each
#' period (\code{what = "density"}), of the growth rate (\code{"growth"}) or
#' of the seasonal effects (\code{"seasonal"}) estimated by
#' \code{\link{bayes_rest_ssm}}. When the model has groups with their own
#' trend, the groups are drawn in different colours.
#'
#' @param x An object of class \code{"ResultSSM"}, as returned by
#'   \code{\link{bayes_rest_ssm}}.
#' @param what Which quantity to plot: \code{"density"} (default),
#'   \code{"growth"} or \code{"seasonal"}.
#' @param ... Additional arguments (currently unused).
#'
#' @return A \code{ggplot} object, invisibly (the plot is printed).
#' @seealso \code{\link{print.ResultSSM}}
#' @export
plot.ResultSSM <- function(x, what = c("density", "growth", "seasonal"), ...) {
  what <- match.arg(what)

  if (what == "seasonal" && is.null(x$summary_seasonal))
    stop("The model has no seasonal effects (seasonal = FALSE).", call. = FALSE)

  df <- as.data.frame(switch(what,
                             density  = x$summary_density,
                             growth   = x$summary_growth,
                             seasonal = x$summary_seasonal))
  df$lower  <- df[["2.5%"]]
  df$median <- df[["50%"]]
  df$upper  <- df[["97.5%"]]
  title <- sprintf("%s (%s, state-space model)", x$species, x$model)

  if (what == "seasonal") {
    df$Months <- factor(df$Months, levels = df$Months)
    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$Months, y = .data$median)) +
      ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
      ggplot2::geom_pointrange(ggplot2::aes(ymin = .data$lower, ymax = .data$upper)) +
      ggplot2::labs(x = "Season", y = "Seasonal effect on the detection rate (log scale)", title = title) +
      ggplot2::theme_bw()
    print(p)
    return(invisible(p))
  }

  y_lab <- if (what == "density") "Density (individuals / km2)" else
    "Growth rate (change in log density per period)"
  if (!is.null(x$group)) {
    df$Group <- factor(df[[x$group]])
    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$Start, y = .data$median,
                                          colour = .data$Group, fill = .data$Group, group = .data$Group)) +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper), alpha = 0.2, colour = NA) +
      ggplot2::labs(colour = x$group, fill = x$group)
  } else {
    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$Start, y = .data$median)) +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper), alpha = 0.2, fill = "steelblue")
  }
  if (what == "growth")
    p <- p + ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = "grey50")
  p <- p +
    ggplot2::geom_line() +
    ggplot2::geom_point() +
    ggplot2::labs(x = "Period", y = y_lab, title = title) +
    ggplot2::theme_bw()
  print(p)
  invisible(p)
}
