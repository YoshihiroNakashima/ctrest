#' Virtual dataset of camera trapping detection data
#'
#' An example of dataset used for estimating animal density using REST/REST-RAD model.
#' It contains 12 species recorded at 100 camera stations (10 transects with 10
#' cameras each; see \code{\link{station_data}}) in two survey terms of about one
#' month each.
#'
#' The data are simulated so that the true density is known. The density of
#' species \emph{k} at station \emph{i} follows
#' \deqn{\log D_{ik} = \log D_k + b1_k x1_i + b2_k[x2_i] + u_k[transect_i],}{
#' log(D_ik) = log(D_k) + b1_k * x1_i + b2_k[x2_i] + u_k[transect_i],}
#' where \code{x1} and \code{x2} are the covariates of
#' \code{\link{station_data}} and \eqn{u_k} are transect random effects
#' (standard deviation 0.3). For \code{SP01}, the species used in the examples,
#' \eqn{D_k = 10} individuals per km^2 (the density at \code{x1 = 0}, \code{x2 = "A"}
#' and a typical transect), \eqn{b1 = 0.5}, and \eqn{b2 = (0, 0.3, -0.3)} for
#' \code{x2 = "A", "B", "C"}. The other species have similar effects (\eqn{b1}
#' around 0.3), so that a hierarchical model over species
#' (\code{\link{bayes_rest_multi}}) is appropriate. Staying times follow a
#' log-normal distribution (mean 4 s, SD 3 s) right-censored at 20 s, the focal
#' area is 1.96 m^2, and counts of videos per camera are over-dispersed. The
#' number of passes per video is 0, 1, 2 or 3 (probabilities 0.4, 0.4, 0.1 and
#' 0.1 on average, i.e. 0.9 passes per video, varying among stations).
#' Rows with \code{Species = "Surveyor"} record the start and the end of each
#' survey term at each station (used to compute the camera trapping effort).
#' The script that generated the data is \code{data-raw/DATASET.R}.
#'
#' @section How the number of passes and the staying time are recorded:
#' Each row is one video. The two codes \code{y = 0} and \code{y = NA} have
#' different meanings and must not be mixed up:
#' \itemize{
#'   \item \code{y = 0}: the video was judged and the animal was detected but
#'     did not enter the focal area. Such a video has no staying time, so
#'     \code{Stay} and \code{Cens} are \code{NA} (not 0).
#'   \item \code{y = NA}: the number of passes was not judged. In this data set
#'     only the \code{"Surveyor"} rows have \code{y = NA}, because the passes of
#'     every video were judged; in a RAD-REST survey the videos outside the
#'     judged subsample have \code{y = NA} (see \code{\link{ssm_detection_data}}).
#' }
#' For RAD-REST, a video with \code{y = NA} is counted in the number of
#' detections but not in the distribution of the number of passes per video
#' (see \code{\link{format_station_data}}). Recording the videos without a pass
#' as \code{NA} instead of \code{0} therefore overestimates the mean number of
#' passes per video and the density.
#'
#' @format ## `detection_data`
#' A data frame with 7 columns:
#' \describe{
#'   \item{Station}{station id detecting an animal pass}
#'   \item{DateTime}{datatime infomation of detections}
#'   \item{Term}{survey terms}
#'   \item{Species}{species name detected}
#'   \item{y}{the number of times an animal passed through the focal area in a single video
#'     (\code{0} if the animal was detected but did not enter the focal area; \code{NA} if not judged)}
#'   \item{Stay}{staying time (seconds) of animals within a focal area (\code{NA} when \code{y = 0})}
#'   \item{Cens}{censoring of the staying time: 1 = right-censored, 0 = observed
#'     (\code{NA} when \code{Stay} is \code{NA})}
#' }
#' @source {simulated data}
"detection_data"
