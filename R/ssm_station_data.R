#' Simulated station data for the state-space model example
#'
#' The 20 camera stations of \code{\link{ssm_detection_data}} and the city
#' (study area) each station belongs to. Used as \code{station_data} of
#' \code{\link{format_ssm_data}}, with \code{group = "City"} to estimate a
#' separate density trend for each city.
#'
#' @format A tibble with 20 rows and 2 variables:
#' \describe{
#'   \item{Station}{Character. Station ID (\code{"ST01"} to \code{"ST20"}).}
#'   \item{City}{Character. \code{"CityA"} (ST01-ST10) or \code{"CityB"} (ST11-ST20).}
#' }
#' @source Simulated by \code{data-raw/DATASET_SSM.R}.
#' @seealso \code{\link{ssm_detection_data}}, \code{\link{format_ssm_data}}
"ssm_station_data"
