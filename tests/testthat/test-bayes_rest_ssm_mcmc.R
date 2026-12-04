# Slow tests: bayes_rest_ssm() runs short MCMC chains on the example data set and the
# structure of the result is checked.
# Run with: Sys.setenv(CTREST_SLOW_TESTS = "true")

skip_on_cran()
skip_if_not(nzchar(Sys.getenv("CTREST_SLOW_TESTS")), "set CTREST_SLOW_TESTS=true to run MCMC tests")

ssm_rad <- suppressMessages(format_ssm_data(
  detection_data = ssm_detection_data, station_data = ssm_station_data, target_species = "SP01",
  model = "RAD-REST", col_name_term = "Term", group = "City"
))

test_that("RAD-REST state-space model with groups, seasonal effects and grouped auxiliary parameters", {
  res <- bayes_rest_ssm(ssm_rad, focal_area = 2.5, stay_family = "lognormal",
                        stay_group = "Season", activity_group = "City", enter_group = "City",
                        rw_order = 2, iter = 600, warmup = 300, chains = 2, thin = 1)
  expect_s3_class(res, "ResultSSM")
  expect_true(res$seasonal)
  dens <- res$summary_density
  expect_equal(nrow(dens), 36 * 2)
  expect_equal(sort(unique(dens$City)), c("CityA", "CityB"))
  expect_true(all(is.finite(dens$mean)) && all(dens$mean > 0))
  expect_equal(dens$Period[dens$City == "CityA"], 1:36)
  expect_equal(nrow(res$summary_growth), 35 * 2)
  expect_equal(nrow(res$summary_seasonal), 12)
  expect_equal(res$summary_seasonal$Months, month.abb)
  expect_equal(sum(res$summary_seasonal$mean), 0, tolerance = 1e-6)
  pars <- res$summary_params
  expect_equal(sum(pars$parameter == "mean_stay"), 12)
  expect_equal(sum(pars$parameter == "mean_pass"), 2)
  expect_true(all(c("sigma_proc", "sigma_station", "sigma_season", "theta_obs", "theta_enter",
                    "sigma_stay_group", "sigma_enter") %in% pars$parameter))
  expect_equal(nrow(res$summary_activity), 2)
  expect_equal(names(res$summary_activity)[1], "City")
  expect_equal(nrow(res$summary_station), 20)
  expect_true(is.finite(res$WAIC))
  expect_s3_class(res$samples, "mcmc.list")
  expect_true(any(grepl("^D\\[", colnames(res$samples[[1]]))))
  expect_false(any(grepl("loglike", colnames(res$samples[[1]]))))
  expect_output(print(res), "State-space density estimation")
  p <- plot(res)
  expect_s3_class(p, "ggplot")
  expect_s3_class(plot(res, what = "growth"), "ggplot")
  expect_s3_class(plot(res, what = "seasonal"), "ggplot")
})

test_that("REST state-space model with quarterly periods, Poisson counts and no station effects", {
  # (half of the SP01 videos have NA passes from 2023-04 on, so REST underestimates the density
  # of this data set; the test checks the structure of the result only)
  ssm_rest <- suppressWarnings(suppressMessages(format_ssm_data(
    detection_data = ssm_detection_data, station_data = ssm_station_data, target_species = "SP01",
    model = "REST", col_name_term = "Term", period_months = 3
  )))
  res <- bayes_rest_ssm(ssm_rest, focal_area = 2.5, stay_family = "gamma", obs_family = "poisson",
                        station_effect = FALSE, rw_order = 1, iter = 400, warmup = 200, chains = 2, thin = 1)
  expect_equal(nrow(res$summary_density), 12)
  expect_false("City" %in% names(res$summary_density))
  expect_equal(nrow(res$summary_seasonal), 4)
  expect_equal(res$summary_seasonal$Months, c("Jan-Mar", "Apr-Jun", "Jul-Sep", "Oct-Dec"))
  expect_null(res$summary_station)
  expect_false(any(c("theta_obs", "sigma_station", "mean_pass") %in% res$summary_params$parameter))
  expect_true("theta_stay" %in% res$summary_params$parameter)
  expect_error(bayes_rest_ssm(ssm_rest, focal_area = 2.5, enter_group = "Season", iter = 10, warmup = 5),
               "RAD-REST only")
  expect_error(plot(res, what = "nope"))
})
