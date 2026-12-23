# Simulated multi-year camera-trap survey for the state-space REST / RAD-REST model.
# Creates `ssm_detection_data` (tidy detection records) and `ssm_station_data`.
# Run from the package root: source("data-raw/DATASET_SSM.R")

suppressPackageStartupMessages({
  library(lubridate)
  library(activity)
})
set.seed(2027)

## ---- Survey design -----------------------------------------------------------------------

cities       <- c("CityA", "CityB")
n_per_city   <- 10L
stations     <- sprintf("ST%02d", seq_len(2L * n_per_city))
station_city <- rep(cities, each = n_per_city)
ssm_station_data <- tibble::tibble(Station = stations, City = station_city)

survey_start <- ymd_hms("2022-04-01 00:00:00", tz = "UTC")   # 2022-04 .. 2025-03
n_month      <- 36L
term_len     <- 2L                                             # cameras serviced every 2 months
n_term       <- n_month %/% term_len
month_index  <- function(dt) (year(dt) - 2022L) * 12L + month(dt) - 3L   # 2022-04 -> 1

## ---- True values ---------------------------------------------------------------------------

focal_area <- 2.5                      # m2
S_km2      <- focal_area * 1e-6
mean_stay  <- 6                        # s (lognormal), sd 4 s, right-censored at 20 s
sd_stay    <- 4
cens_time  <- 20
pass_prob  <- c(0.45, 0.35, 0.12, 0.08)                         # P(0, 1, 2, 3 passes per video)
E_pass     <- sum(pass_prob * (0:3))                            # 0.83
sigma_station <- 0.3                                            # sd of the station effects (log scale)
theta_nb   <- 8                                                 # gamma heterogeneity of the station-month rate
rho_true   <- 0.35 * cos(2 * pi * (1:12 - 10) / 12)             # month effect on the detection rate (peak October)

t_idx <- seq_len(n_month)
log_D_true <- rbind(
  CityA = log(15) - 0.5 * (1 - exp(-(t_idx - 1) / 12)),         # 15 -> ~9.3 individuals / km2 (decline, then stable)
  CityB = log(8)  + 0.45 * (t_idx - 1) / (n_month - 1)          # 8 -> ~12.5 individuals / km2 (steady increase)
)
D_true <- exp(log_D_true)

# Activity: bimodal (dawn and dusk); the "true" activity level is the kernel estimate of a large sample
r_act_seconds <- function(n) {
  peak <- sample(c(5.5, 18.5), n, replace = TRUE, prob = c(0.55, 0.45))
  (rnorm(n, peak, 2.2) %% 24) * 3600
}
big_sample <- 2 * pi * r_act_seconds(20000) / 86400
act_true   <- unname(fitact(big_sample, bw = bwcalc(big_sample, K = 3), sample = "none")@act[1])

rlnorm2 <- function(n, mean, sd) {
  sdlog   <- sqrt(log((sd / mean)^2 + 1))
  meanlog <- log(mean) - sdlog^2 / 2
  rlnorm(n, meanlog, sdlog)
}

## ---- Camera operation sessions ---------------------------------------------------------------
# The cameras are visited every two months (18 terms). A session runs from one visit to the
# next; with probability 0.2 the camera stops early (battery or memory card failure).

sessions <- list()
for (i in seq_along(stations)) {
  visits <- survey_start %m+% months(term_len * (0:n_term)) + days(sample(0:4, n_term + 1, replace = TRUE)) +
    hours(round(runif(n_term + 1, 8, 16)))
  # the cameras are collected on the last day of the survey (2025-03-31)
  visits[n_term + 1] <- survey_start %m+% months(n_month) - hours(round(runif(1, 1, 16)))
  for (k in seq_len(n_term)) {
    s_start <- visits[k]
    s_end   <- visits[k + 1]
    if (runif(1) < 0.2) s_end <- min(s_end, s_start + days(round(runif(1, 10, 45))))
    sessions[[length(sessions) + 1]] <- data.frame(
      Station = stations[i], Term = sprintf("term%02d", k), Start = s_start, End = s_end,
      stringsAsFactors = FALSE
    )
  }
}
sessions <- do.call(rbind, sessions)

## ---- Detections ------------------------------------------------------------------------------

u_sp01 <- rnorm(length(stations), 0, sigma_station)
u_sp02 <- rnorm(length(stations), 0, sigma_station)
p_station <- t(sapply(seq_along(stations), function(i) {
  g <- rgamma(4, shape = pass_prob * 15, rate = 1)
  g / sum(g)
}))

simulate_species <- function(species, log_D_city, u, rho, with_passes = TRUE) {
  out <- list()
  for (k in seq_len(nrow(sessions))) {
    i  <- match(sessions$Station[k], stations)
    ci <- match(station_city[i], cities)
    s_start <- sessions$Start[k]
    s_end   <- sessions$End[k]
    bounds  <- floor_date(s_start, "month") %m+% months(0:(month_index(s_end) - month_index(s_start) + 1))
    for (j in seq_len(length(bounds) - 1)) {
      a <- max(s_start, bounds[j])
      b <- min(s_end, bounds[j + 1])
      if (b <= a) next
      t     <- month_index(a)
      T_sec <- as.numeric(difftime(b, a, units = "secs"))
      lambda <- exp(log_D_city[ci, t] + u[i] + rho[month(a)]) * S_km2 * T_sec * act_true / mean_stay / E_pass
      n <- rpois(1, lambda * rgamma(1, shape = theta_nb, rate = theta_nb))
      if (n == 0) next
      n_days <- as.numeric(difftime(b, a, units = "days"))
      dt <- as_datetime(as_date(a) + floor(runif(n, 0, ceiling(n_days)))) + r_act_seconds(n)
      bad <- dt < a | dt >= b
      dt[bad] <- a + runif(sum(bad), 0, T_sec)
      stay <- round(rlnorm2(n, mean_stay, sd_stay), 1)
      stay[stay <= 0] <- 0.1
      cens <- as.numeric(stay > cens_time)
      stay[cens == 1] <- cens_time
      y <- if (with_passes) sample(0:3, n, replace = TRUE, prob = p_station[i, ]) else rep(1L, n)
      # A video with y = 0 is one in which the animal never entered the focal area:
      # there is no staying time to measure, so Stay and Cens are NA.
      stay[y == 0] <- NA
      cens[y == 0] <- NA
      out[[length(out) + 1]] <- data.frame(
        Station  = stations[i],
        DateTime = dt,
        Term     = sessions$Term[k],
        Species  = species,
        y        = y,
        Stay     = stay,
        Cens     = cens,
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, out)
}

sp01 <- simulate_species("SP01", log_D_true, u_sp01, rho_true)
# A second species with a constant density of 3 individuals / km2 and no seasonality
sp02 <- simulate_species("SP02", matrix(log(3), nrow = 2, ncol = n_month), u_sp02, rep(0, 12))

# The passes were judged for all videos of the first year and for a random half afterwards (RAD-REST).
# A video that was not judged has neither a pass count nor a staying time.
sub_idx    <- which(sp01$DateTime >= ymd("2023-04-01", tz = "UTC"))
not_judged <- sample(sub_idx, round(length(sub_idx) / 2))
sp01$y[not_judged]    <- NA
sp01$Stay[not_judged] <- NA
sp01$Cens[not_judged] <- NA

# Rows marking the set-up and the collection of the cameras (start and end of every session)
surveyor <- data.frame(
  Station  = rep(sessions$Station, 2),
  DateTime = c(sessions$Start, sessions$End),
  Term     = rep(sessions$Term, 2),
  Species  = "Surveyor",
  y = NA_integer_, Stay = NA_real_, Cens = NA_real_,
  stringsAsFactors = FALSE
)

ssm_detection_data <- rbind(sp01, sp02, surveyor)
ssm_detection_data$y <- as.integer(ssm_detection_data$y)
ssm_detection_data <- ssm_detection_data[order(ssm_detection_data$Station, ssm_detection_data$DateTime), ]
rownames(ssm_detection_data) <- NULL
ssm_detection_data <- tibble::as_tibble(ssm_detection_data)

cat(sprintf("True activity level: %.3f; records: %d (SP01: %d, SP02: %d, Surveyor: %d)\n",
            act_true, nrow(ssm_detection_data), nrow(sp01), nrow(sp02), nrow(surveyor)))
cat("True density (individuals / km2), first and last month:\n")
print(round(D_true[, c(1, n_month)], 2))

usethis::use_data(ssm_detection_data, overwrite = TRUE)
usethis::use_data(ssm_station_data, overwrite = TRUE)
