# Tests of format_station_data() with hand-made records (expected values worked out by hand):
# the meaning of 0 and NA in the number of passes, and the warning given when the videos
# without a pass seem to have been recorded as NA (RAD-REST).

det_pass <- data.frame(
  Station = c("A", "A", "A", "A", "B", "B", "B", "A"),
  Species = c("SP", "SP", "SP", "SP", "SP", "SP", "SP", "OTHER"),
  y       = c(0, 1, 2, NA, 0, 0, 1, NA),
  stringsAsFactors = FALSE
)
st_pass <- data.frame(Station = c("A", "B", "C"), x1 = c(0.1, 0.2, 0.3), stringsAsFactors = FALSE)

# Runs format_station_data() and returns its value, its messages and its warnings about the
# pass counts. Other warnings (deprecation notes of the tidyverse packages, which are shown
# only inside tests) are not of interest here.
run_fmt <- function(det, model, station_data = st_pass) {
  w <- character(0)
  m <- character(0)
  value <- withCallingHandlers(
    format_station_data(det, station_data, col_name_station = "Station", col_name_species = "Species",
                        col_name_y = "y", model = model),
    warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") },
    message = function(cnd) { m <<- c(m, conditionMessage(cnd)); invokeRestart("muffleMessage") }
  )
  list(value = as.data.frame(value), messages = m,
       pass_warnings = w[grepl("No judged video has 0 passes", w)])
}

test_that("REST sums the passes, and 0 and NA passes give the same Y", {
  r <- run_fmt(det_pass, "REST")
  expect_match(r$messages, "2 record\\(s\\) with NA in 'y' were removed before aggregation")
  d <- r$value
  expect_equal(d$Species, rep(c("OTHER", "SP"), each = 3))
  expect_equal(d$Station, rep(c("A", "B", "C"), 2))
  expect_equal(d$Y, c(0, 0, 0, 3, 1, 0))
  expect_equal(d$x1, rep(c(0.1, 0.2, 0.3), 2))

  det_na <- det_pass
  det_na$y[!is.na(det_na$y) & det_na$y == 0] <- NA
  r_na <- run_fmt(det_na, "REST")
  expect_length(r_na$pass_warnings, 0)   # the warning is for RAD-REST only
  expect_equal(r_na$value$Y, d$Y)
})

test_that("RAD-REST counts videos with NA passes in N only and videos without a pass in y_0", {
  r <- run_fmt(det_pass, "RAD-REST")
  expect_match(r$messages, "2 of 8 record\\(s\\) have NA in 'y' \\(not judged\\)")
  expect_length(r$pass_warnings, 0)
  sp <- r$value[r$value$Species == "SP", ]
  expect_equal(sp$Station, c("A", "B", "C"))
  expect_equal(sp$N,   c(4, 3, 0))        # the video with NA passes is counted in N
  expect_equal(sp$y_0, c(1, 2, 0))        # videos without a pass
  expect_equal(sp$y_1, c(1, 1, 0))
  expect_equal(sp$y_2, c(1, 0, 0))
  ot <- r$value[r$value$Species == "OTHER", ]
  expect_equal(ot$N, c(1, 0, 0))          # no judged video: no warning for this species
  expect_equal(ot$y_0 + ot$y_1 + ot$y_2, c(0, 0, 0))
})

test_that("RAD-REST warns when the videos without a pass seem to be recorded as NA", {
  det_na <- det_pass
  det_na$y[!is.na(det_na$y) & det_na$y == 0] <- NA
  r <- run_fmt(det_na, "RAD-REST")
  expect_length(r$pass_warnings, 1)
  expect_match(r$pass_warnings, "No judged video has 0 passes for SP,")
  expect_match(r$pass_warnings, "must be recorded as 0, not NA")
  expect_false(grepl("OTHER", r$pass_warnings))
  sp <- r$value[r$value$Species == "SP", ]
  expect_equal(sp$N,   c(4, 3, 0))        # the videos are still counted in N ...
  expect_equal(sp$y_0, c(0, 0, 0))        # ... but are missing from y_0
  expect_equal(sp$y_1, c(1, 1, 0))
})

test_that("RAD-REST gives no warning when every video was judged, even without 0 passes", {
  det_all <- det_pass[!is.na(det_pass$y) & det_pass$y > 0, ]
  r <- run_fmt(det_all, "RAD-REST")
  expect_length(r$pass_warnings, 0)
  expect_equal(r$value$y_0, c(0, 0, 0))
})

test_that("in the example data sets the videos without a pass have no staying time", {
  zero <- !is.na(detection_data$y) & detection_data$y == 0
  pass <- !is.na(detection_data$y) & detection_data$y > 0
  expect_true(any(zero))
  expect_true(all(is.na(detection_data$Stay[zero])) && all(is.na(detection_data$Cens[zero])))
  expect_false(anyNA(detection_data$Stay[pass]) || anyNA(detection_data$Cens[pass]))

  no_stay <- is.na(ssm_detection_data$y) | ssm_detection_data$y == 0   # no pass, or not judged
  expect_true(all(is.na(ssm_detection_data$Stay[no_stay])) && all(is.na(ssm_detection_data$Cens[no_stay])))
  expect_false(anyNA(ssm_detection_data$Stay[!no_stay]) || anyNA(ssm_detection_data$Cens[!no_stay]))

  r <- run_fmt(detection_data, "RAD-REST", station_data = station_data)
  expect_length(r$pass_warnings, 0)
})
