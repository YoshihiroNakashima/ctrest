# Tests of format_ssm_data() with hand-made records (expected values worked out by hand).

det_small <- data.frame(
  Station  = c("A", "A", "A", "A", "B", "B", "B"),
  DateTime = as.POSIXct(c("2024-01-10 08:00:00", "2024-01-20 09:00:00", "2024-02-05 10:00:00",
                          "2024-03-15 11:00:00", "2024-02-10 12:00:00", "2024-02-10 12:10:00",
                          "2024-02-12 20:00:00"), tz = "UTC"),
  Species  = c("SP", "SP", "SP", "SP", "SP", "SP", "OTHER"),
  y        = c(1, 2, NA, 0, 3, 1, 1),
  Stay     = c(5, 12, 20, 3, 7, NA, 2),
  Cens     = c(0, 0, 1, 0, 0, 0, 0),
  stringsAsFactors = FALSE
)
eff_small <- data.frame(
  Station = c("A", "A", "B"),
  Start   = c("2024-01-05 00:00:00", "2024-02-01 00:00:00", "2024-02-01 00:00:00"),
  End     = c("2024-01-25 00:00:00", "2024-03-20 00:00:00", "2024-02-20 12:00:00"),
  stringsAsFactors = FALSE
)
st_small <- data.frame(Station = c("A", "B"), City = c("X", "Y"), stringsAsFactors = FALSE)

test_that("periods, effort and counts are built from an effort table (REST)", {
  expect_warning(
    d <- suppressMessages(format_ssm_data(det_small, st_small, target_species = "SP", model = "REST",
                                          effort_data = eff_small, group = "City")),
    "NA passes"
  )
  expect_s3_class(d, "ctrest_ssm_data")
  expect_equal(d$periods$Label, c("2024-01", "2024-02", "2024-03"))
  expect_equal(d$periods$Season, 1:3)
  expect_equal(d$periods$Year, rep(2024L, 3))
  expect_equal(d$periods$Start, as.Date(c("2024-01-01", "2024-02-01", "2024-03-01")))
  expect_equal(d$periods$End,   as.Date(c("2024-01-31", "2024-02-29", "2024-03-31")))
  expect_equal(d$n_season, 12L)

  cnt <- as.data.frame(d$count)
  expect_equal(cnt$Station, c("A", "A", "A", "B"))
  expect_equal(cnt$Period,  c(1L, 2L, 3L, 2L))
  expect_equal(cnt$Effort,  c(20, 29, 19, 19.5))        # overlap of the sessions with the months (days)
  expect_equal(cnt$City,    c("X", "X", "X", "Y"))
  expect_equal(cnt$Month,   c(1L, 2L, 3L, 2L))
  expect_equal(cnt$Y,       c(3, 0, 0, 4))             # NA passes removed; OTHER species ignored

  expect_equal(nrow(d$stay), 5)                        # the NA staying time is dropped
  expect_equal(d$stay$Stay, c(5, 12, 20, 3, 7))
  expect_equal(d$stay$Cens, c(0, 0, 1, 0, 0))
  expect_equal(d$stay$Period, c(1L, 1L, 2L, 3L, 2L))
  expect_equal(d$stay$City, c("X", "X", "X", "X", "Y"))

  expect_equal(nrow(d$activity), 5)                    # B: 12:10 is within 30 min of 12:00
  expect_equal(d$activity$time[1], 2 * pi * 8 / 24)
  expect_equal(d$activity$Season, c(1L, 1L, 2L, 3L, 2L))
  expect_equal(d$stations$Station, c("A", "B"))
  expect_equal(d$effort_source, "operation sessions of 'effort_data'")
  expect_output(print(d), "state-space model")
})

test_that("RAD-REST counts N and the pass classes y_0, y_1, ...", {
  d <- suppressMessages(format_ssm_data(det_small, st_small, target_species = "SP", model = "RAD-REST",
                                        effort_data = eff_small))
  cnt <- as.data.frame(d$count)
  expect_equal(cnt$N, c(2L, 1L, 1L, 2L))
  expect_equal(names(cnt)[grep("^y_", names(cnt))], paste0("y_", 0:3))
  expect_equal(cnt$y_0, c(0L, 0L, 1L, 0L))
  expect_equal(cnt$y_1, c(1L, 0L, 0L, 1L))
  expect_equal(cnt$y_2, c(1L, 0L, 0L, 0L))
  expect_equal(cnt$y_3, c(0L, 0L, 0L, 1L))
  expect_null(d$group)
  expect_false("City" %in% names(cnt))
})

test_that("RAD-REST warns when the videos without a pass seem to be recorded as NA", {
  # det_small has a judged video with 0 passes: no warning
  expect_no_warning(suppressMessages(format_ssm_data(det_small, st_small, target_species = "SP",
                                                     model = "RAD-REST", effort_data = eff_small)))
  det_na <- det_small
  det_na$y[!is.na(det_na$y) & det_na$y == 0] <- NA   # the video without a pass recorded as NA
  expect_warning(
    d <- suppressMessages(format_ssm_data(det_na, st_small, target_species = "SP", model = "RAD-REST",
                                          effort_data = eff_small)),
    "must be recorded as 0, not NA"
  )
  cnt <- as.data.frame(d$count)
  expect_equal(cnt$N, c(2L, 1L, 1L, 2L))               # still counted in N ...
  expect_equal(cnt$y_0, c(0L, 0L, 0L, 0L))             # ... but missing from y_0
})

test_that("detections outside the sessions are excluded with a warning", {
  det2 <- rbind(det_small, data.frame(Station = "A", DateTime = as.POSIXct("2024-01-30 08:00:00", tz = "UTC"),
                                      Species = "SP", y = 1, Stay = 4, Cens = 0))
  expect_warning(
    expect_warning(
      d <- suppressMessages(format_ssm_data(det2, st_small, target_species = "SP", model = "REST",
                                            effort_data = eff_small)),
      "outside the camera operation sessions"
    ),
    "NA passes"
  )
  expect_equal(as.data.frame(d$count)$Y, c(3, 0, 0, 4))
  expect_equal(nrow(d$stay), 5)
})

test_that("sessions are derived from the detection records within each term when no effort table is given", {
  det3 <- data.frame(
    Station  = c("A", "A", "A", "A", "A", "A"),
    DateTime = as.POSIXct(c("2024-01-05 09:00:00", "2024-01-15 10:00:00", "2024-01-25 09:00:00",
                            "2024-03-01 09:00:00", "2024-03-10 10:00:00", "2024-03-31 09:00:00"), tz = "UTC"),
    Term     = c("t1", "t1", "t1", "t2", "t2", "t2"),
    Species  = c("Surveyor", "SP", "Surveyor", "Surveyor", "SP", "Surveyor"),
    y        = c(NA, 1, NA, NA, 2, NA),
    Stay     = c(NA, 3, NA, NA, 4, NA),
    Cens     = c(NA, 0, NA, NA, 0, NA),
    stringsAsFactors = FALSE
  )
  d <- suppressMessages(format_ssm_data(det3, data.frame(Station = "A"), target_species = "SP",
                                        model = "REST", col_name_term = "Term"))
  expect_equal(d$periods$Label, c("2024-01", "2024-02", "2024-03"))
  cnt <- as.data.frame(d$count)
  expect_equal(cnt$Period, c(1L, 3L))                 # no effort in February (between the terms)
  expect_equal(cnt$Effort, c(20, 30))
  expect_equal(cnt$Y, c(1, 2))
  expect_equal(nrow(d$sessions), 2)
  expect_equal(d$sessions$Term, c("t1", "t2"))
})

test_that("multi-month periods are aligned with the calendar year", {
  eff4 <- data.frame(Station = "A", Start = "2024-02-10 00:00:00", End = "2024-05-20 00:00:00")
  det4 <- det_small[det_small$Station == "A", ]
  det4$DateTime <- as.POSIXct(c("2024-02-15 08:00:00", "2024-03-20 09:00:00", "2024-04-05 10:00:00",
                                "2024-05-15 11:00:00"), tz = "UTC")
  d <- suppressWarnings(suppressMessages(format_ssm_data(det4, data.frame(Station = "A"), target_species = "SP",
                                                         model = "REST", effort_data = eff4, period_months = 3)))
  expect_equal(d$periods$Start, as.Date(c("2024-01-01", "2024-04-01")))
  expect_equal(d$periods$Season, 1:2)
  expect_equal(d$n_season, 4L)
  expect_equal(d$periods$Label, c("2024-01/2024-03", "2024-04/2024-06"))
  cnt <- as.data.frame(d$count)
  expect_equal(cnt$Effort, c(as.numeric(as.Date("2024-04-01") - as.Date("2024-02-10")),
                             as.numeric(as.Date("2024-05-20") - as.Date("2024-04-01"))))
  expect_equal(cnt$Y, c(3, 0))                        # Feb (1) + Mar (2); Apr NA, May 0
})

test_that("input errors are reported", {
  expect_error(format_ssm_data(det_small, st_small, target_species = "NOPE", model = "REST",
                               effort_data = eff_small), "No records of target_species")
  expect_error(format_ssm_data(det_small, st_small, target_species = "SP", model = "REST",
                               effort_data = eff_small, period_months = 5), "period_months")
  expect_error(format_ssm_data(det_small, st_small, target_species = "SP", model = "REST",
                               effort_data = eff_small, group = "Region"), "not a column of 'station_data'")
  expect_error(format_ssm_data(det_small, st_small, target_species = "SP", model = "REST",
                               effort_data = eff_small[, c("Station", "Start")]), "not found in 'effort_data'")
})

test_that("the example data set is formatted for both models", {
  d_rad <- suppressMessages(format_ssm_data(ssm_detection_data, ssm_station_data, target_species = "SP01",
                                            model = "RAD-REST", col_name_term = "Term", group = "City"))
  expect_equal(nrow(d_rad$periods), 36)
  expect_equal(d_rad$periods$Label[c(1, 36)], c("2022-04", "2025-03"))
  expect_equal(nrow(d_rad$stations), 20)
  expect_true(all(d_rad$count$Effort > 0))
  expect_true(all(d_rad$count$N >= rowSums(d_rad$count[, grep("^y_", names(d_rad$count))])))
  expect_equal(sort(unique(d_rad$count$City)), c("CityA", "CityB"))
  expect_true(all(d_rad$stay$Stay > 0))
  expect_warning(
    d_rest <- suppressMessages(format_ssm_data(ssm_detection_data, ssm_station_data, target_species = "SP01",
                                               model = "REST", col_name_term = "Term", period_months = 3)),
    "RAD-REST"
  )
  expect_equal(nrow(d_rest$periods), 12)
  expect_equal(d_rest$n_season, 4L)
  expect_true("Y" %in% names(d_rest$count))
})

test_that("internal helpers parse node indices and grouping levels", {
  expect_equal(.ssm_idx(c("D[1, 2]", "D[10, 3]")), matrix(c(1L, 10L, 2L, 3L), ncol = 2))
  expect_equal(.ssm_idx(c("u[5]", "u[12]")), matrix(c(5L, 12L), ncol = 1))
  d <- suppressWarnings(suppressMessages(format_ssm_data(det_small, st_small, target_species = "SP", model = "REST",
                                                         effort_data = eff_small, group = "City")))
  g <- .ssm_grouping(d, "City", "stay_group", as.data.frame(d$count), as.data.frame(d$stay))
  expect_equal(g$levels, c("X", "Y"))
  expect_equal(g$count_idx, c(1L, 1L, 1L, 2L))
  expect_equal(g$df_idx, c(1L, 1L, 1L, 1L, 2L))
  g0 <- .ssm_grouping(d, NULL, "stay_group", as.data.frame(d$count), as.data.frame(d$stay))
  expect_equal(g0$count_idx, rep(1L, 4))
  expect_error(.ssm_grouping(d, "Transect", "stay_group", as.data.frame(d$count), as.data.frame(d$stay)),
               "must be NULL or one of")
})
