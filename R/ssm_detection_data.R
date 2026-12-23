#' Simulated multi-year detection data for the state-space model example
#'
#' Tidy detection records (one row per video) of a simulated three-year
#' camera-trap survey (April 2022 to March 2025) of 20 stations in two cities
#' (\code{\link{ssm_station_data}}), in the same format as
#' \code{\link{detection_data}}. The cameras were visited every two months (18
#' terms); each visit ends one operation session and starts the next, and some
#' sessions ended early (camera failure). Rows with \code{Species == "Surveyor"}
#' mark the start and the end of every session, so that
#' \code{\link{format_ssm_data}} can derive the camera operation sessions from
#' the records (\code{col_name_term = "Term"}).
#'
#' @format A tibble with 6045 rows and 7 variables:
#' \describe{
#'   \item{Station}{Character. Station ID (\code{"ST01"} to \code{"ST20"}).}
#'   \item{DateTime}{POSIXct (UTC). Date and time of the video.}
#'   \item{Term}{Character. Survey term (\code{"term01"} to \code{"term18"}).}
#'   \item{Species}{Character. \code{"SP01"} (4175 videos; the species of the
#'     example), \code{"SP02"} (1150) or \code{"Surveyor"} (720).}
#'   \item{y}{Integer. Number of passes through the focal area in the video
#'     (0-3). For SP01, \code{NA} for a random half of the videos from April
#'     2023 on (passes judged for a subsample of the videos, as in RAD-REST).}
#'   \item{Stay}{Numeric. Staying time in the focal area (seconds),
#'     right-censored at 20 s. \code{NA} for the videos without a pass
#'     (\code{y = 0}) and for the videos that were not judged (\code{y = NA}).}
#'   \item{Cens}{Numeric. 1 if the staying time is censored, 0 otherwise
#'     (\code{NA} when \code{Stay} is \code{NA}).}
#' }
#'
#' @details
#' True values used in the simulation of SP01 (focal area 2.5 m\eqn{^2}):
#' \itemize{
#'   \item Density (individuals / km\eqn{^2}): CityA declines from 15 to about
#'     9.4 (\eqn{\log D_t = \log 15 - 0.5 (1 - e^{-(t-1)/12})}); CityB increases
#'     from 8 to about 12.5 (\eqn{\log D_t = \log 8 + 0.45 (t-1)/35}).
#'   \item Seasonal effect on the detection rate:
#'     \eqn{\rho_m = 0.35 \cos(2\pi (m - 10)/12)} (peak in October, sum zero).
#'   \item Station effects: normal with standard deviation 0.3 (log scale);
#'     gamma heterogeneity of the station-month detection rate with shape 8
#'     (negative binomial counts).
#'   \item Staying time: lognormal with mean 6 s and standard deviation 4 s.
#'   \item Number of passes per video: probabilities 0.45, 0.35, 0.12, 0.08
#'     (0-3 passes; mean 0.83), varying between stations.
#'   \item Activity: bimodal (dawn and dusk); activity level 0.43.
#' }
#' SP02 has a constant density of 3 individuals / km\eqn{^2} and no seasonality.
#'
#' @source Simulated by \code{data-raw/DATASET_SSM.R}.
#' @seealso \code{\link{ssm_station_data}}, \code{\link{format_ssm_data}},
#'   \code{\link{bayes_rest_ssm}}
"ssm_detection_data"
