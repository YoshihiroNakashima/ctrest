#' Format tidy detection data for the state-space REST / RAD-REST model
#'
#' Converts tidy camera-trap detection records (one row per video) into the
#' period-by-station data used by \code{\link{bayes_rest_ssm}}: the number of
#' detections (REST: total number of passes; RAD-REST: number of videos and the
#' distribution of the number of passes per video) and the camera-trapping
#' effort of every station in every period, together with the staying times and
#' the detection times (for the activity level) of the target species, each
#' labelled with the period it belongs to.
#'
#' @details
#' \strong{Periods.} Time is divided into calendar periods of
#' \code{period_months} months (1 = monthly, 3 = quarterly, ...). The periods
#' are aligned with the calendar year (for example quarterly periods start in
#' January, April, July and October) and run from the first period in which a
#' camera operated to the last one. Each period has a \code{Season} index, the
#' position of the period in the year (1 to \code{12 / period_months}), which
#' \code{\link{bayes_rest_ssm}} uses for the seasonal effects, and a
#' \code{Year}, the calendar year in which the period starts.
#'
#' \strong{Effort.} The effort (in days) of a station in a period is the length
#' of the overlap between the period and the operation sessions of the
#' camera. When \code{effort_data} is given, it is the table of the operation
#' sessions (one row per session, with the station, the start and the end). When
#' it is \code{NULL}, each session is taken to run from the first to the last
#' detection record of the station (of any species, including rows that only
#' mark the set-up and the collection of the camera, such as the
#' \code{"Surveyor"} rows of \code{\link{detection_data}}), within each survey
#' term when \code{col_name_term} is given (as in \code{\link{add_effort}}).
#' Station-period combinations with no effort are dropped. Detections of the
#' target species outside every session of their station are excluded with a
#' warning, because no effort corresponds to them.
#'
#' \strong{Pass counts.} For \code{"REST"}, \code{Y} is the total number of
#' passes in the period; videos with \code{NA} passes are dropped with a
#' warning, because REST needs the passes of every video. For
#' \code{"RAD-REST"}, \code{N} is the number of videos and \code{y_0},
#' \code{y_1}, ... the numbers of judged videos with 0, 1, ... passes; videos
#' whose pass count is \code{NA} are counted in \code{N} only, so the passes
#' may be judged for a subsample of the videos (see \code{\link{select_videos}}).
#' A video in which the animal did not enter the focal area must be recorded
#' as \code{0}, not as \code{NA}: otherwise it is missing from \code{y_0} and
#' the density is overestimated (see the Details of
#' \code{\link{format_station_data}}). A warning is given when the target
#' species has \code{NA} pass counts but no judged video with \code{0} passes.
#' A video with \code{0} passes has no staying time (\code{NA} in the staying
#' time and censoring columns).
#'
#' @param detection_data A data frame of detection records with a station
#'   column, a datetime column, a species column, a column with the number of
#'   passes per video, a staying time column and a censoring indicator column.
#' @param station_data A data frame with one row per camera station. Must
#'   contain the station column; may contain a grouping column (see
#'   \code{group}).
#' @param target_species Character. The species to be analysed.
#' @param model \code{"REST"} or \code{"RAD-REST"}.
#' @param col_name_station,col_name_datetime,col_name_species,col_name_y,col_name_stay,col_name_cens
#'   Names of the columns of \code{detection_data} holding the station ID, the
#'   datetime (\code{POSIXct}, or text such as \code{"YYYY-MM-DD HH:MM:SS"}),
#'   the species, the number of passes per video, the staying time (seconds)
#'   and the censoring indicator (0 = observed, 1 = right-censored).
#' @param col_name_term Optional name of the column of \code{detection_data}
#'   with the survey term. Used only when \code{effort_data} is \code{NULL}:
#'   the operation sessions are then determined within each station and term.
#' @param effort_data Optional data frame of camera operation sessions with the
#'   station, start and end columns named by \code{col_name_station},
#'   \code{col_name_start} and \code{col_name_end}. One row per session; a
#'   station may have several sessions.
#' @param col_name_start,col_name_end Names of the start and end columns of
#'   \code{effort_data}.
#' @param group Optional name of a column of \code{station_data} that assigns
#'   each station to a group (for example a municipality or a study area).
#'   \code{\link{bayes_rest_ssm}} then estimates a separate density trend for
#'   each group.
#' @param period_months Length of a period in months: 1, 2, 3, 4, 6 or 12.
#'   Default 1 (monthly periods).
#' @param indep_time Minimum interval (minutes) between two detections at the
#'   same station for them to be independent, used for the activity data (see
#'   \code{\link{format_activity}}). Default 30.
#'
#' @return A list of class \code{"ctrest_ssm_data"} with components
#' \describe{
#'   \item{\code{count}}{Data frame with one row per station and period with
#'     effort: \code{Station}, \code{Period}, \code{Year}, \code{Month} (the
#'     calendar month in which the period starts), \code{Season}, the group
#'     column (if any), \code{Effort} (days) and the counts (\code{Y} for REST;
#'     \code{N}, \code{y_0}, \code{y_1}, ... for RAD-REST).}
#'   \item{\code{stay}}{Data frame of the staying times of the target species
#'     (\code{Stay}, \code{Cens}) with the same station and period columns.}
#'   \item{\code{activity}}{Data frame of the independent detections with the
#'     detection time in radians (\code{time}) and the same columns.}
#'   \item{\code{periods}}{Data frame of the periods: \code{Period},
#'     \code{Start}, \code{End} (dates), \code{Year}, \code{Month},
#'     \code{Season}, \code{Label}.}
#'   \item{\code{stations}}{\code{station_data} restricted to the stations with
#'     effort, with the station column named \code{Station}.}
#'   \item{\code{sessions}}{The camera operation sessions used for the effort.}
#'   \item{\code{species}, \code{model}, \code{group}, \code{period_months},
#'     \code{n_season}, \code{effort_source}}{The settings.}
#' }
#'
#' @seealso \code{\link{bayes_rest_ssm}} to fit the model,
#'   \code{\link{ssm_detection_data}} for an example data set.
#' @export
#' @importFrom lubridate parse_date_time
#' @examples
#' ssm_data <- format_ssm_data(
#'   detection_data = ssm_detection_data,
#'   station_data   = ssm_station_data,
#'   target_species = "SP01",
#'   model          = "RAD-REST",
#'   col_name_term  = "Term",
#'   group          = "City"
#' )
#' print(ssm_data)
#' head(ssm_data$count)
format_ssm_data <- function(detection_data,
                            station_data,
                            target_species,
                            model             = c("REST", "RAD-REST"),
                            col_name_station  = "Station",
                            col_name_datetime = "DateTime",
                            col_name_species  = "Species",
                            col_name_y        = "y",
                            col_name_stay     = "Stay",
                            col_name_cens     = "Cens",
                            col_name_term     = NULL,
                            effort_data       = NULL,
                            col_name_start    = "Start",
                            col_name_end      = "End",
                            group             = NULL,
                            period_months     = 1,
                            indep_time        = 30) {

  # --- Input validation -------------------------------------------------------

  model <- match.arg(model)
  if (!is.data.frame(detection_data))
    stop("'detection_data' must be a data frame.", call. = FALSE)
  if (nrow(detection_data) == 0)
    stop("'detection_data' is empty (0 rows).", call. = FALSE)
  if (!is.data.frame(station_data))
    stop("'station_data' must be a data frame.", call. = FALSE)
  if (!is.character(target_species) || length(target_species) != 1 || is.na(target_species))
    stop("'target_species' must be a single character string.", call. = FALSE)

  for (nm in c("col_name_station", "col_name_datetime", "col_name_species",
               "col_name_y", "col_name_stay", "col_name_cens", "col_name_start", "col_name_end")) {
    if (!is.character(get(nm)) || length(get(nm)) != 1)
      stop(sprintf("'%s' must be a single character string.", nm), call. = FALSE)
  }
  if (!is.null(col_name_term) && (!is.character(col_name_term) || length(col_name_term) != 1))
    stop("'col_name_term' must be a single character string or NULL.", call. = FALSE)
  if (!is.null(group) && (!is.character(group) || length(group) != 1))
    stop("'group' must be a single character string (a column of 'station_data') or NULL.", call. = FALSE)
  if (!is.numeric(period_months) || length(period_months) != 1 ||
      !period_months %in% c(1, 2, 3, 4, 6, 12))
    stop("'period_months' must be 1, 2, 3, 4, 6 or 12 (the periods must divide the year).", call. = FALSE)
  period_months <- as.integer(period_months)
  if (!is.numeric(indep_time) || length(indep_time) != 1 || !is.finite(indep_time) || indep_time < 0)
    stop("'indep_time' must be a single non-negative number (minutes).", call. = FALSE)

  req_cols <- c(col_name_station, col_name_datetime, col_name_species, col_name_y,
                col_name_stay, col_name_cens, col_name_term)
  miss <- setdiff(req_cols, colnames(detection_data))
  if (length(miss) > 0)
    stop(sprintf("Column(s) not found in 'detection_data': %s\n  Available columns: %s",
                 paste(miss, collapse = ", "), paste(colnames(detection_data), collapse = ", ")),
         call. = FALSE)
  if (!col_name_station %in% colnames(station_data))
    stop(sprintf("Column '%s' not found in 'station_data'.\n  Available columns: %s",
                 col_name_station, paste(colnames(station_data), collapse = ", ")), call. = FALSE)
  if (any(duplicated(station_data[[col_name_station]])))
    stop("'station_data' must have exactly one row per station.", call. = FALSE)
  if (!is.null(group)) {
    if (!group %in% colnames(station_data))
      stop(sprintf("The group column '%s' is not a column of 'station_data'.", group), call. = FALSE)
    if (group %in% c("Station", "Period", "Year", "Month", "Season", "Effort", "Y", "N", "Stay", "Cens", "time"))
      stop(sprintf("'%s' cannot be used as the group column: the name is reserved.", group), call. = FALSE)
    if (anyNA(station_data[[group]]))
      stop(sprintf("The group column '%s' of 'station_data' has missing values.", group), call. = FALSE)
  }
  if (!is.null(effort_data)) {
    if (!is.data.frame(effort_data))
      stop("'effort_data' must be a data frame or NULL.", call. = FALSE)
    miss_e <- setdiff(c(col_name_station, col_name_start, col_name_end), colnames(effort_data))
    if (length(miss_e) > 0)
      stop(sprintf("Column(s) not found in 'effort_data': %s", paste(miss_e, collapse = ", ")),
           call. = FALSE)
  }

  # --- Stations ---------------------------------------------------------------

  stations_df <- as.data.frame(station_data, stringsAsFactors = FALSE)
  if (col_name_station != "Station" && "Station" %in% colnames(stations_df))
    stations_df$Station <- NULL
  names(stations_df)[names(stations_df) == col_name_station] <- "Station"
  stations_df$Station <- as.character(stations_df$Station)
  stations_df <- stations_df[order(stations_df$Station), , drop = FALSE]
  rownames(stations_df) <- NULL
  station_levels <- stations_df$Station

  # --- Detection records ------------------------------------------------------

  det_station <- as.character(detection_data[[col_name_station]])
  det_species <- as.character(detection_data[[col_name_species]])
  det_dt      <- .ssm_parse_datetime(detection_data[[col_name_datetime]], col_name_datetime)
  # time zone used for the sessions and the period boundaries (that of the detection times)
  tz_use      <- attr(det_dt, "tzone")
  if (is.null(tz_use) || length(tz_use) == 0 || !nzchar(tz_use[1])) tz_use <- Sys.timezone()
  tz_use      <- tz_use[1]

  if (!any(det_species == target_species, na.rm = TRUE))
    stop(sprintf("No records of target_species '%s' in 'detection_data'. Species found: %s",
                 target_species, paste(utils::head(sort(unique(stats::na.omit(det_species))), 10), collapse = ", ")),
         call. = FALSE)

  unknown_st <- setdiff(unique(det_station[!is.na(det_station)]), station_levels)
  if (length(unknown_st) > 0)
    warning(sprintf("Station(s) in 'detection_data' not found in 'station_data' are ignored: %s",
                    paste(unknown_st, collapse = ", ")), call. = FALSE)

  # --- Camera operation sessions ----------------------------------------------

  if (is.null(effort_data)) {
    keep <- !is.na(det_dt) & det_station %in% station_levels
    term <- if (!is.null(col_name_term)) as.character(detection_data[[col_name_term]]) else rep("all", length(det_station))
    keep <- keep & !is.na(term)
    key  <- paste(det_station[keep], term[keep], sep = "\r")
    if (!any(keep))
      stop("No detection record with a valid datetime and a known station: the operation sessions cannot be derived.",
           call. = FALSE)
    sessions <- data.frame(
      Station = as.character(tapply(det_station[keep], key, function(z) z[1])),
      Term    = as.character(tapply(term[keep], key, function(z) z[1])),
      Start   = as.POSIXct(as.numeric(tapply(as.numeric(det_dt[keep]), key, min)), origin = "1970-01-01", tz = tz_use),
      End     = as.POSIXct(as.numeric(tapply(as.numeric(det_dt[keep]), key, max)), origin = "1970-01-01", tz = tz_use),
      stringsAsFactors = FALSE
    )
    if (is.null(col_name_term)) sessions$Term <- NULL
    effort_source <- "first and last detection record of each station"
    if (!is.null(col_name_term)) effort_source <- paste(effort_source, "within each term")
  } else {
    sessions <- data.frame(
      Station = as.character(effort_data[[col_name_station]]),
      Start   = .ssm_parse_datetime(effort_data[[col_name_start]], col_name_start, tz = tz_use),
      End     = .ssm_parse_datetime(effort_data[[col_name_end]],   col_name_end,   tz = tz_use),
      stringsAsFactors = FALSE
    )
    if (!is.null(col_name_term) && col_name_term %in% colnames(effort_data))
      sessions$Term <- as.character(effort_data[[col_name_term]])
    bad <- is.na(sessions$Start) | is.na(sessions$End) | is.na(sessions$Station)
    if (any(bad)) {
      warning(sprintf("%d session(s) of 'effort_data' with missing station, start or end are ignored.", sum(bad)),
              call. = FALSE)
      sessions <- sessions[!bad, , drop = FALSE]
    }
    unknown_e <- setdiff(unique(sessions$Station), station_levels)
    if (length(unknown_e) > 0) {
      warning(sprintf("Station(s) in 'effort_data' not found in 'station_data' are ignored: %s",
                      paste(unknown_e, collapse = ", ")), call. = FALSE)
      sessions <- sessions[sessions$Station %in% station_levels, , drop = FALSE]
    }
    effort_source <- "operation sessions of 'effort_data'"
  }
  rownames(sessions) <- NULL

  zero_len <- sessions$End <= sessions$Start
  if (any(zero_len)) {
    warning(sprintf("%d session(s) whose end is not after the start are ignored (stations: %s).",
                    sum(zero_len), paste(unique(sessions$Station[zero_len]), collapse = ", ")), call. = FALSE)
    sessions <- sessions[!zero_len, , drop = FALSE]
  }
  if (nrow(sessions) == 0)
    stop("No camera operation session with a positive length was found.", call. = FALSE)
  sessions <- sessions[order(sessions$Station, sessions$Start), , drop = FALSE]
  rownames(sessions) <- NULL
  sessions$Days <- as.numeric(difftime(sessions$End, sessions$Start, units = "days"))

  no_session <- setdiff(station_levels, unique(sessions$Station))
  if (length(no_session) > 0) {
    message(sprintf("Note: %d station(s) of 'station_data' have no operation session and are dropped: %s",
                    length(no_session), paste(no_session, collapse = ", ")))
    stations_df    <- stations_df[!stations_df$Station %in% no_session, , drop = FALSE]
    rownames(stations_df) <- NULL
    station_levels <- stations_df$Station
  }

  # --- Periods ----------------------------------------------------------------

  first_start <- min(sessions$Start)
  last_end    <- max(sessions$End)
  y0 <- as.integer(format(first_start, "%Y"))
  m0 <- as.integer(format(first_start, "%m"))
  m0 <- ((m0 - 1L) %/% period_months) * period_months + 1L           # align with the calendar year
  y1 <- as.integer(format(last_end, "%Y"))
  m1 <- as.integer(format(last_end, "%m"))
  n_period <- ((y1 - y0) * 12L + (m1 - m0)) %/% period_months + 1L

  p_start <- seq(as.Date(sprintf("%04d-%02d-01", y0, m0)), by = paste(period_months, "months"),
                 length.out = n_period + 1L)
  period_start_date <- p_start[seq_len(n_period)]
  period_end_date   <- p_start[seq_len(n_period) + 1L] - 1L            # last day of the period
  ps_num <- as.numeric(as.POSIXct(format(period_start_date), tz = tz_use))
  pe_num <- as.numeric(as.POSIXct(format(p_start[seq_len(n_period) + 1L]), tz = tz_use))   # exclusive end

  p_month  <- as.integer(format(period_start_date, "%m"))
  p_year   <- as.integer(format(period_start_date, "%Y"))
  n_season <- 12L %/% period_months
  p_season <- (p_month - 1L) %/% period_months + 1L
  p_label  <- if (period_months == 1L) format(period_start_date, "%Y-%m") else
    paste(format(period_start_date, "%Y-%m"), format(period_end_date, "%Y-%m"), sep = "/")

  periods <- data.frame(
    Period = seq_len(n_period), Start = period_start_date, End = period_end_date,
    Year = p_year, Month = p_month, Season = p_season, Label = p_label,
    stringsAsFactors = FALSE
  )

  # --- Effort: overlap (days) of the sessions with the periods -------------------

  s_start <- as.numeric(sessions$Start)
  s_end   <- as.numeric(sessions$End)
  overlap <- outer(s_end, pe_num, pmin) - outer(s_start, ps_num, pmax)       # sessions x periods (seconds)
  overlap[overlap < 0] <- 0
  overlap <- overlap / 86400
  effort_mat <- rowsum(overlap, group = sessions$Station, reorder = TRUE)     # stations x periods
  effort_mat <- effort_mat[match(station_levels, rownames(effort_mat)), , drop = FALSE]
  effort_mat[is.na(effort_mat)] <- 0

  cells <- which(effort_mat > 0, arr.ind = TRUE)
  cells <- cells[order(cells[, 1], cells[, 2]), , drop = FALSE]
  n_obs <- nrow(cells)
  obs_key <- paste(cells[, 1], cells[, 2])

  # --- Detections of the target species ----------------------------------------

  is_target <- !is.na(det_species) & det_species == target_species
  n_target_all <- sum(is_target)
  is_target <- is_target & !is.na(det_dt) & det_station %in% station_levels
  if (n_target_all > sum(is_target))
    message(sprintf("%d record(s) of '%s' with an unparsable datetime or an unknown station were excluded.",
                    n_target_all - sum(is_target), target_species))

  tgt <- data.frame(
    Station  = det_station[is_target],
    DateTime = det_dt[is_target],
    y        = suppressWarnings(as.numeric(detection_data[[col_name_y]][is_target])),
    Stay     = suppressWarnings(as.numeric(detection_data[[col_name_stay]][is_target])),
    Cens     = suppressWarnings(as.integer(detection_data[[col_name_cens]][is_target])),
    stringsAsFactors = FALSE
  )

  # inside an operation session of the station?
  t_num  <- as.numeric(tgt$DateTime)
  inside <- rep(FALSE, nrow(tgt))
  for (k in seq_len(nrow(sessions))) {
    idx <- tgt$Station == sessions$Station[k] & t_num >= s_start[k] & t_num <= s_end[k]
    inside[idx] <- TRUE
  }
  if (any(!inside)) {
    warning(sprintf(paste0("%d detection(s) of '%s' fall outside the camera operation sessions of their ",
                           "station and are excluded (no effort corresponds to them)."),
                    sum(!inside), target_species), call. = FALSE)
    tgt   <- tgt[inside, , drop = FALSE]
    t_num <- t_num[inside]
  }
  if (nrow(tgt) == 0)
    stop(sprintf("No detection of '%s' falls within the camera operation sessions.", target_species), call. = FALSE)
  tgt$Period     <- findInterval(t_num, ps_num)
  tgt$StationIdx <- match(tgt$Station, station_levels)
  tgt_key        <- paste(tgt$StationIdx, tgt$Period)
  tgt$Row        <- match(tgt_key, obs_key)                      # row of `count`
  if (anyNA(tgt$Row))                                           # cannot happen: detections are inside sessions
    stop("Internal error: a detection could not be assigned to a station-period with effort.", call. = FALSE)

  # --- Count table --------------------------------------------------------------

  count <- data.frame(
    Station = station_levels[cells[, 1]],
    Period  = as.integer(cells[, 2]),
    stringsAsFactors = FALSE
  )
  count$Year   <- periods$Year[count$Period]
  count$Month  <- periods$Month[count$Period]
  count$Season <- periods$Season[count$Period]
  if (!is.null(group))
    count[[group]] <- stations_df[[group]][match(count$Station, stations_df$Station)]
  count$Effort <- effort_mat[cells]

  if (model == "REST") {
    n_na_y <- sum(is.na(tgt$y))
    if (n_na_y > 0)
      warning(sprintf(paste0("%d of %d video(s) of '%s' have NA passes and are dropped from the pass counts. ",
                             "REST needs the number of passes of every video; when the passes were judged ",
                             "for a subsample of the videos, use model = \"RAD-REST\"."),
                      n_na_y, nrow(tgt), target_species), call. = FALSE)
    if (any(tgt$y < 0, na.rm = TRUE))
      stop(sprintf("Column '%s' contains negative values. Pass counts must be non-negative.", col_name_y), call. = FALSE)
    Y <- tapply(tgt$y[!is.na(tgt$y)], factor(tgt$Row[!is.na(tgt$y)], levels = seq_len(n_obs)), sum)
    Y[is.na(Y)] <- 0
    count$Y <- as.numeric(Y)
  } else {
    judged <- !is.na(tgt$y)
    if (!any(judged))
      stop(sprintf("RAD-REST needs the number of passes of at least some videos, but column '%s' is all NA for '%s'.",
                   col_name_y, target_species), call. = FALSE)
    if (any(tgt$y[judged] < 0) || any(tgt$y[judged] != floor(tgt$y[judged])))
      stop(sprintf("Column '%s' must contain non-negative integers (number of passes per video) for RAD-REST.",
                   col_name_y), call. = FALSE)
    if (sum(!judged) > 0)
      message(sprintf("%d of %d video(s) of '%s' have NA passes (not judged): counted in N but not in y_0, y_1, ...",
                      sum(!judged), nrow(tgt), target_species))
    # NA passes but no judged video with 0 passes: the videos without a pass may have been recorded as NA
    if (sum(!judged) > 0 && !any(tgt$y[judged] == 0))
      .warn_no_zero_pass(target_species, col_name_y)
    count$N <- as.integer(tabulate(tgt$Row, nbins = n_obs))
    K <- max(tgt$y[judged])
    ymat <- table(factor(tgt$Row[judged], levels = seq_len(n_obs)), factor(tgt$y[judged], levels = 0:K))
    ymat <- matrix(as.integer(ymat), nrow = n_obs, dimnames = list(NULL, paste0("y_", 0:K)))
    count <- cbind(count, as.data.frame(ymat))
  }
  rownames(count) <- NULL

  # --- Staying time table -------------------------------------------------------

  stay <- tgt[, c("Station", "Period"), drop = FALSE]
  stay$Year   <- periods$Year[stay$Period]
  stay$Month  <- periods$Month[stay$Period]
  stay$Season <- periods$Season[stay$Period]
  if (!is.null(group)) stay[[group]] <- count[[group]][tgt$Row]
  stay$Stay <- tgt$Stay
  stay$Cens <- tgt$Cens
  bad_cens <- !is.na(stay$Cens) & !stay$Cens %in% c(0L, 1L)
  if (any(bad_cens))
    stop(sprintf("Column '%s' must contain only 0 (observed) and 1 (right-censored).", col_name_cens), call. = FALSE)
  n_nonpos <- sum(!is.na(stay$Stay) & (stay$Stay <= 0 | !is.finite(stay$Stay)))
  if (n_nonpos > 0)
    warning(sprintf("%d staying time(s) that are not positive and finite are excluded.", n_nonpos), call. = FALSE)
  keep_stay <- !is.na(stay$Stay) & !is.na(stay$Cens) & is.finite(stay$Stay) & stay$Stay > 0
  n_na_stay <- sum(is.na(stay$Stay) | is.na(stay$Cens))
  if (n_na_stay > 0)
    message(sprintf("%d record(s) with a missing staying time or censoring indicator are excluded from the staying times.",
                    n_na_stay))
  stay <- stay[keep_stay, , drop = FALSE]
  rownames(stay) <- NULL
  if (nrow(stay) == 0)
    stop(sprintf("No valid staying time of '%s' remains.", target_species), call. = FALSE)

  # --- Activity table (independent detections) ---------------------------------

  ord <- order(tgt$Station, tgt$DateTime)
  st_o <- tgt$Station[ord]
  tn_o <- t_num[ord]
  indep <- c(TRUE, (st_o[-1] != st_o[-length(st_o)]) |
               ((tn_o[-1] - tn_o[-length(tn_o)]) / 60 > indep_time))
  act_idx <- ord[indep]
  activity <- tgt[act_idx, c("Station", "Period"), drop = FALSE]
  activity$Year   <- periods$Year[activity$Period]
  activity$Month  <- periods$Month[activity$Period]
  activity$Season <- periods$Season[activity$Period]
  if (!is.null(group)) activity[[group]] <- count[[group]][tgt$Row[act_idx]]
  dt_act <- tgt$DateTime[act_idx]
  activity$time <- 2 * pi * (as.numeric(format(dt_act, "%H")) * 3600 +
                               as.numeric(format(dt_act, "%M")) * 60 +
                               as.numeric(format(dt_act, "%S"))) / 86400
  rownames(activity) <- NULL

  structure(
    list(
      count         = tibble::as_tibble(count),
      stay          = tibble::as_tibble(stay),
      activity      = tibble::as_tibble(activity),
      periods       = tibble::as_tibble(periods),
      stations      = tibble::as_tibble(stations_df),
      sessions      = tibble::as_tibble(sessions),
      species       = target_species,
      model         = model,
      group         = group,
      period_months = period_months,
      n_season      = n_season,
      indep_time    = indep_time,
      effort_source = effort_source
    ),
    class = "ctrest_ssm_data"
  )
}

#' Print method for ctrest_ssm_data objects
#'
#' @param x An object of class \code{"ctrest_ssm_data"}, as returned by
#'   \code{\link{format_ssm_data}}.
#' @param ... Additional arguments (currently unused).
#' @return Invisibly returns \code{x}.
#' @export
print.ctrest_ssm_data <- function(x, ...) {
  per <- x$periods
  cat("\n=== ctrest: data for the state-space model ===\n")
  cat(sprintf("Species       : %s\n", x$species))
  cat(sprintf("Model         : %s\n", x$model))
  cat(sprintf("Periods       : %d periods of %d month(s), %s to %s (%d seasons per year)\n",
              nrow(per), x$period_months, per$Label[1], per$Label[nrow(per)], x$n_season))
  cat(sprintf("Stations      : %d\n", nrow(x$stations)))
  if (!is.null(x$group)) {
    g <- x$stations[[x$group]]
    cat(sprintf("Groups (%s): %s\n", x$group,
                paste(sprintf("%s (%d)", names(table(g)), as.integer(table(g))), collapse = ", ")))
  }
  cat(sprintf("Effort        : %.1f camera-days in %d station-periods (%s)\n",
              sum(x$count$Effort), nrow(x$count), x$effort_source))
  if (x$model == "REST") {
    cat(sprintf("Passes        : %g in total\n", sum(x$count$Y)))
  } else {
    y_cols <- grep("^y_\\d+$", names(x$count), value = TRUE)
    cat(sprintf("Videos        : %d in total, %d judged (pass classes: %s)\n",
                sum(x$count$N), sum(as.matrix(x$count[, y_cols])), paste(y_cols, collapse = ", ")))
  }
  cat(sprintf("Staying times : %d (%d censored)\n", nrow(x$stay), sum(x$stay$Cens == 1)))
  cat(sprintf("Activity      : %d independent detections (indep_time = %g min)\n",
              nrow(x$activity), x$indep_time))
  cat("\nComponents: $count, $stay, $activity, $periods, $stations, $sessions\n\n")
  invisible(x)
}

# Parse a datetime column: POSIXct is kept; Date and text are parsed
#' @noRd
.ssm_parse_datetime <- function(x, col_label, tz = "") {
  if (inherits(x, "POSIXt")) return(as.POSIXct(x))
  if (inherits(x, "Date")) return(as.POSIXct(format(x), tz = tz))
  raw    <- as.character(x)
  filled <- ifelse(!is.na(raw) & !grepl(":", raw), paste0(raw, " 00:00"), raw)
  parsed <- suppressWarnings(lubridate::parse_date_time(
    filled, orders = c("Ymd HMS", "Ymd HM", "Ymd H", "Ymd"), tz = tz, quiet = TRUE))
  n_fail <- sum(is.na(parsed) & !is.na(raw))
  if (all(is.na(parsed)))
    stop(sprintf(paste0("Could not parse any datetime value in column '%s'.\n  Example value seen: \"%s\"\n",
                        "  Supported formats: 'YYYY-MM-DD HH:MM:SS', 'YYYY/MM/DD HH:MM', 'YYYY-MM-DD'.\n",
                        "  Alternatively, convert the column to POSIXct before calling this function."),
                 col_label, raw[!is.na(raw)][1]), call. = FALSE)
  if (n_fail > 0)
    warning(sprintf("%d of %d datetime value(s) in column '%s' could not be parsed and are excluded.",
                    n_fail, length(parsed), col_label), call. = FALSE)
  parsed
}
