
# ctrest

**ctrest** is an R package for estimating the density of ground-dwelling
mammals and birds from **camera-trap video data** using the **REST**
(Random Encounter and Staying Time) model or the **RAD-REST** (Random
Encounter and Staying Time model Relying on All Detections) model.

Both models are non-invasive, require no individual recognition, and
work with standard video recordings from fixed camera traps.

------------------------------------------------------------------------

## Background

The REST model estimates animal density from two key measurements
recorded for every video clip:

1.  **Number of passes** — how many times the animal entered the focal
    area (the area clearly visible in the camera’s field of view) in
    that clip.
2.  **Staying time** — how long the animal spent inside the focal area.

Combined with **camera trapping effort** (days) and an estimate of the
**proportion of time the animal is active**, the REST model derives
density without requiring a conventional distance-sampling survey
(Nakashima et al. 2018).

The **RAD-REST** model is an extension that relaxes the requirement of
counting passes in every video: it is sufficient to count passes in a
random subsample, which greatly reduces the annotation workload
(Nakashima et al. 2026).

------------------------------------------------------------------------

## Installation

``` r
# install.packages("devtools")
devtools::install_github("YoshihiroNakashima/ctrest", build_vignettes = TRUE)
```

For a guided tour after installation:

``` r
library(ctrest)
```

### System requirements

- R ≥ 4.1
- [NIMBLE](https://r-nimble.org/) is used internally for Bayesian MCMC.
  On Windows, [Rtools](https://cran.r-project.org/bin/windows/Rtools/)
  must be installed. On macOS, Xcode Command Line Tools are required.
- A multi-core CPU is strongly recommended because chains are run in
  parallel.

------------------------------------------------------------------------

## Choosing between REST and RAD-REST

| Situation                                      | Recommended model |
|------------------------------------------------|-------------------|
| Passes are counted for every video             | REST              |
| Passes are counted for a random subsample only | RAD-REST          |
| You want to minimise annotation time           | RAD-REST          |
| You want the simplest possible workflow        | REST              |

REST data can always be analysed with RAD-REST (but not vice versa).

------------------------------------------------------------------------

## Workflow overview

    detection_data ──┬── format_station_data() ──── add_effort() ──────────────────┐
                     ├── format_stay()                                               │
                     │         └── bayes_stay_selection()   (optional)              ├──▶ bayes_rest()
                     └── format_activity()                                           │
    station_data   ──┘                                                               │
                                                                                     └──▶ bayes_rest_multi()

The analysis has five stages:

1.  **Format station data** (`format_station_data` + `add_effort`)
2.  **Format staying time data** (`format_stay`)
3.  **Format activity data** (`format_activity`)
4.  *(Optional)* **Select the staying time distribution**
    (`bayes_stay_selection`)
5.  **Estimate density** (`bayes_rest` or `bayes_rest_multi`)

For surveys that run over many months or years, the **state-space
model** (`format_ssm_data()` + `bayes_rest_ssm()`) replaces these stages
and estimates the density in every period (for example every month)
instead of a single value; see “State-space model: density trends in
multi-year surveys” below.

------------------------------------------------------------------------

## Example datasets

Two example datasets ship with the package:

``` r
library(ctrest)

head(detection_data)
head(station_data)
```

**`detection_data`** has one row per video clip and contains:

| Column | Description |
|----|----|
| `Station` | Camera station ID |
| `DateTime` | Date and time of detection |
| `Term` | Survey round / visit ID |
| `Species` | Species detected |
| `y` | Number of passes through the focal area in this clip |
| `Stay` | Staying time (seconds) inside the focal area |
| `Cens` | Censoring flag: `1` = right-censored (animal still in frame at clip end), `0` = observed |

**`station_data`** has one row per camera station and contains:

| Column     | Description                                                 |
|------------|-------------------------------------------------------------|
| `Station`  | Camera station ID (matches `detection_data$Station`)        |
| `x1`       | A continuous environmental covariate                        |
| `x2`       | A categorical environmental covariate (`"A"`, `"B"`, `"C"`) |
| `Transect` | Transect ID (`"TR01"`–`"TR10"`, 10 cameras per transect)    |

Both datasets are simulated, so the true density is known. The density
of each species depends on `x1`, `x2` and the transect: for `SP01`, the
species used in the examples below, density is multiplied by exp(0.5) ≈
1.65 for each unit increase in `x1`, is 1.35 times higher at `x2 = "B"`
and 0.74 times as high at `x2 = "C"`, relative to `x2 = "A"`, and
differs among transects (standard deviation of the transect effect on
the log scale: 0.3). The other species have similar effects, which makes
the data suitable for the hierarchical model of `bayes_rest_multi()`.
See `?detection_data` for details, and `data-raw/DATASET.R` for the code
that generated the data.

Two further datasets, `ssm_detection_data` and `ssm_station_data` (a
simulated three-year survey of 20 cameras in two cities), are used in
the state-space model section below.

------------------------------------------------------------------------

## Stage 1: Format station data

`format_station_data()` aggregates the per-video pass counts into
**station-level summaries** and joins station covariates.

For the REST model it produces a column `Y` (total passes per station).
For RAD-REST it produces `N` (total detections) and columns `y_0`,
`y_1`, `y_2`, … (counts of *judged* videos with 0, 1, 2, … passes).
Videos whose pass count is `NA` are not judged: they are counted in `N`
but not in `y_*`, so the sum of `y_*` can be smaller than `N`.

``` r
# REST
station_data_rest <- format_station_data(
  detection_data   = detection_data,
  station_data     = station_data,
  col_name_station = "Station",
  col_name_species = "Species",
  col_name_y       = "y",
  model            = "REST"
)

head(station_data_rest)
```

``` r
# RAD-REST
station_data_rad <- format_station_data(
  detection_data   = detection_data,
  station_data     = station_data,
  col_name_station = "Station",
  col_name_species = "Species",
  col_name_y       = "y",
  model            = "RAD-REST"
)
#> 400 of 7854 record(s) have NA in 'y' (not judged): counted in N but excluded from y_0, y_1, ...

head(station_data_rad)
#> # A tibble: 6 × 10
#>   Station Species     N   y_0   y_1   y_2   y_3     x1 x2    Transect
#>   <chr>   <chr>   <int> <int> <int> <int> <int>  <dbl> <chr> <chr>   
#> 1 ST001   SP01        3     1     1     0     1 -0.223 C     TR01    
#> 2 ST002   SP01       11     5     6     0     0  0.880 B     TR01    
#> 3 ST003   SP01       11     6     4     0     1  0.556 C     TR01    
#> 4 ST004   SP01        6     4     0     0     2 -0.836 C     TR01    
#> 5 ST005   SP01        7     3     2     0     2 -0.667 B     TR01    
#> 6 ST006   SP01       11     3     5     0     3  1.00  C     TR01
```

### Compute camera trapping effort

`add_effort()` calculates **how many days each camera was operating** by
computing the span between the first and last detection at each station
(within each survey term, if `col_name_term` is supplied).

Set `plot = TRUE` to display a Gantt-style timeline of camera operation
— a useful sanity check before running models.

``` r
station_effort_rest <- add_effort(
  detection_data         = detection_data,
  station_data_formatted = station_data_rest,
  col_name_station       = "Station",
  col_name_datetime      = "DateTime",
  col_name_term          = "Term",   # NULL if there are no survey rounds
  plot                   = TRUE
)

head(station_effort_rest)
```

> **Note.** The effort estimate (last detection − first detection) is an
> approximation. For more accurate estimates, provide actual camera
> operation logs directly.

------------------------------------------------------------------------

## Stage 2: Format staying time data

`format_stay()` joins the detection records to station metadata, renames
the key columns to the standard names expected by the model functions,
and flags any data quality issues.

``` r
stay_data <- format_stay(
  detection_data   = detection_data,
  station_data     = station_data,
  col_name_station = "Station",
  col_name_species = "Species",
  col_name_stay    = "Stay",
  col_name_cens    = "Cens"
)
#> 400 record(s) with missing values in 'Stay' or 'Cens' were excluded.

head(stay_data)
#> # A tibble: 6 × 7
#>   Station Species  Stay  Cens     x1 x2    Transect
#>   <chr>   <chr>   <dbl> <int>  <dbl> <chr> <chr>   
#> 1 ST001   SP01     10.2     0 -0.223 C     TR01    
#> 2 ST001   SP01      4.9     0 -0.223 C     TR01    
#> 3 ST001   SP01      1.6     0 -0.223 C     TR01    
#> 4 ST002   SP01      1.1     0  0.880 B     TR01    
#> 5 ST002   SP01      0.7     0  0.880 B     TR01    
#> 6 ST002   SP01      4.4     0  0.880 B     TR01
```

The output contains `Station`, `Species`, `Stay` (seconds), `Cens`
(0/1), and all covariates from `station_data`. Rows with missing or
non-positive staying times are removed automatically, with a message
reporting how many were dropped.

------------------------------------------------------------------------

## Stage 3: Format activity data

`format_activity()` converts detection datetimes to **radians on a \[0,
2π\] scale** so that 00:00 = 0 and 23:59 ≈ 2π. It also filters for
independent detections (one detection per station per species per
`indep_time`-minute window).

``` r
activity_data <- format_activity(
  detection_data    = detection_data,
  col_name_station  = "Station",
  col_name_species  = "Species",
  col_name_datetime = "DateTime",
  indep_time        = 30   # minimum minutes between independent detections
)

head(activity_data)
#> # A tibble: 6 × 3
#>   Species  Station  time
#>   <chr>    <chr>   <dbl>
#> 1 Surveyor ST001    2.97
#> 2 SP10     ST001    1.68
#> 3 SP07     ST001    2.97
#> 4 SP01     ST001    1.68
#> 5 SP04     ST001    2.97
#> 6 SP03     ST001    2.97
```

------------------------------------------------------------------------

## Stage 4 (optional): Select the staying time covariate model

`bayes_stay_selection()` compares candidate **covariate models** for
staying time via WAIC for a **single** chosen probability distribution.
To also compare distributions, call the function separately for each
candidate (e.g. `"lognormal"`, `"gamma"`, `"weibull"`) and compare the
best WAIC values across runs.

Supported distributions for `stay_family`: `"exponential"`, `"gamma"`,
`"weibull"`, `"lognormal"`.

``` r
stay_sel <- bayes_stay_selection(
  formula_stay       = Stay ~ 1 + x1,   # covariates on mean staying time
  random_effect_stay = NULL,             # or "Station" for a station-level random intercept
  stay_data          = stay_data,
  col_name_cens      = "Cens",
  stay_family        = "lognormal",      # distribution to evaluate
  iter               = 5000,
  warmup             = 1000,
  chains             = 3,
  thin               = 4,
  all_comb           = TRUE,             # if TRUE, compare all covariate subsets of formula_stay
  target_species     = "SP01"
)

print(stay_sel)
```

The printed output shows:

- A WAIC table (columns: `Model`, `Family`, `Random_effect`, `WAIC`,
  `Note`) comparing all covariate subsets for the chosen distribution,
  with the best model marked.
- Posterior estimates of the mean staying time from the best model.
- Convergence diagnostics (Rhat).
- A Bayesian p-value assessing model fit.

You can access the raw MCMC samples for further diagnostics:

``` r
MCMCvis::MCMCtrace(stay_sel$samples, pdf = FALSE)
```

------------------------------------------------------------------------

## Stage 5: Estimate density — REST model

Pass the data prepared in Stages 1–4 to `bayes_rest()` with
`model = "REST"`. Set `focal_area` to the size of the camera’s focal
area in **square metres**.

``` r
result_rest <- bayes_rest(
  formula_stay        = Stay ~ 1 + x1,
  formula_density     = ~ 1,             # density model (no LHS)
  formula_enter       = ~ 1,             # required argument; ignored for REST
  station_effort_data = station_effort_rest,
  stay_data           = stay_data,
  activity_data       = activity_data,
  random_effect_stay  = NULL,
  activity_estimation = "kernel",        # "kernel" or "mixture"
  bw_adj              = 1.0,             # bandwidth adjustment for kernel estimation
  stay_family         = "lognormal",     # from bayes_stay_selection output
  focal_area          = 1.96,            # focal area in m²
  iter                = 5000,
  warmup              = 1000,
  chains              = 3,
  thin                = 2,
  model               = "REST",
  all_comb            = FALSE,           # TRUE = compare all density covariate subsets
  target_species      = "SP01"
)
```

### Activity estimation: kernel vs mixture

The `activity_estimation` argument controls how the proportion of time
the animal is active is estimated:

| Value | Method | Notes |
|----|----|----|
| `"kernel"` | Fixed kernel density (Rowcliffe et al. 2014) | Fast; `bw_adj` controls bandwidth |
| `"mixture"` | Nonparametric von Mises mixture (Nakashima et al. 2025) | Fully Bayesian; propagates uncertainty; `C` sets max components |

The mixture method is recommended when activity patterns are complex
(e.g., multimodal) or when you want activity uncertainty to propagate
into the density estimate.

### Interpreting the output

``` r
print(result_rest)
```

The printed summary shows:

    === ctrest: Density estimation ===
    Species    : SP01
    Model      : REST
    Stay family: lognormal

    --- Model comparison (WAIC) ---
      Model  random_effect_stay   WAIC  Note
      ~ 1    NULL               1234.5  <- best

    --- Posterior estimates (best model) ---
      Species  Station  Variable    mean    sd   lower  median   upper  Rhat  n.eff     cv
      SP01     All      density    0.052  0.008  0.038   0.051   0.069  1.00   3000  0.154
      SP01     All      mean_stay  4.230  0.312  3.640   4.218   4.872  1.00   3000  0.074

    --- Convergence ---
      All 12 monitored parameter(s): Rhat <= 1.1.

    Note: Full MCMC samples : $samples
          Long-format samples: $tidy_samples
          ...

- **`density`** (individuals per km²) — divide by 100 to convert to
  individuals per ha.
- **`mean_stay`** — posterior mean of mean staying time in seconds.
- **Rhat** — the Gelman-Rubin convergence diagnostic. Values ≤ 1.1
  indicate good convergence. If Rhat is large, increase `iter` or
  `chains`.
- **n.eff** — effective sample size. Values ≥ 1000 are generally
  acceptable.
- **cv** — coefficient of variation (sd / mean).

### Accessing raw MCMC samples

``` r
# Full posterior samples (coda::mcmc.list)
result_rest$samples

# Long-format tibble — useful for ggplot2
result_rest$tidy_samples

# Trace plots
MCMCvis::MCMCtrace(result_rest$samples, pdf = FALSE)

# Density plot of a parameter
MCMCvis::MCMCplot(result_rest$samples, params = "density")

# Full posterior summary table
print(result_rest$summary_result)
```

### Activity curve (mixture method only)

When `activity_estimation = "mixture"`, the output includes
`$activity_curve`, a data frame of the posterior activity density
function evaluated on a fine time grid. This can be plotted directly
(replace `result_mix` with your own mixture-based result):

``` r
library(ggplot2)

ggplot(result_mix$activity_curve, aes(x = x)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "steelblue", alpha = 0.3) +
  geom_line(aes(y = mean), colour = "steelblue") +
  scale_x_continuous(
    name   = "Time of day",
    breaks = c(0, pi / 2, pi, 3 * pi / 2, 2 * pi),
    labels = c("00:00", "06:00", "12:00", "18:00", "24:00")
  ) +
  ylab("Activity density") +
  theme_bw()
```

### Covariates in the density model

When covariates are included in `formula_density` (or `formula_stay`),
one row per station is returned in `$summary_result`, showing
station-specific estimates. The density predicted from the covariates is
returned in `$summary_prediction`, whose first rows are also shown by
`print()` (see the next section). `random_effect_density = "Transect"`
adds a transect-level random intercept (a camera-level random intercept
is always included):

``` r
result_cov <- bayes_rest(
  formula_stay          = Stay ~ 1,
  formula_density       = ~ 1 + x1 + x2,  # density varies with x1 (continuous) and x2 (categorical)
  formula_enter         = ~ 1,
  station_effort_data   = station_effort_rest,
  stay_data             = stay_data,
  random_effect_density = "Transect",     # transect-level random intercept
  activity_data         = activity_data,
  activity_estimation   = "kernel",
  stay_family           = "lognormal",
  focal_area            = 1.96,
  iter                  = 20000,          # categorical covariates need longer chains
  warmup                = 4000,
  chains                = 3,
  thin                  = 8,
  model                 = "REST",
  target_species        = "SP01"
)

print(result_cov)
# One row per station
print(result_cov$summary_result)
```

Use `all_comb = TRUE` to automatically compare all possible covariate
subsets via WAIC and select the best model:

``` r
result_allcomb <- bayes_rest(
  formula_stay        = Stay ~ 1,
  formula_density     = ~ 1 + x1 + x2,   # candidate covariates
  formula_enter       = ~ 1,
  station_effort_data = station_effort_rest,
  stay_data           = stay_data,
  activity_data       = activity_data,
  activity_estimation = "kernel",
  stay_family         = "lognormal",
  focal_area          = 1.96,
  iter                = 5000,
  warmup              = 1000,
  chains              = 3,
  thin                = 2,
  model               = "REST",
  all_comb            = TRUE,             # fit all 4 subsets: ~1, ~x1, ~x2, ~x1+x2
  target_species      = "SP01"
)
print(result_allcomb)
# WAIC table for all candidate models
print(result_allcomb$WAIC)
```

#### Covariates and random effects in the staying time model

The density formula uses the mean staying time of each station. When
`formula_stay` has covariates or `random_effect_stay` is given, the mean
staying time is calculated for each station from the covariates of the
station and the random effect of the group of the station. Therefore,
the covariates of `formula_stay` must also be columns of
`station_effort_data`, and the column given in `random_effect_stay`
(e.g., `"Station"` or `"Transect"`) must exist in both `stay_data` and
`station_effort_data`. A group without staying time records takes its
random effect from the prior, and its uncertainty is carried over to the
density. Without covariates and random effects, one mean staying time is
used for all stations.

### Density predicted from covariates

`$summary_prediction` contains the **density predicted from the
covariates** in `formula_density` (individuals per km²: posterior mean,
sd, median and 95% credible interval). By default, one *profile* per
covariate is returned: the covariate is varied over its observed values
(a 25-point grid from the minimum to the maximum for a continuous
covariate) while the other covariates are held at their mean
(continuous) or most frequent value (categorical). The column `Profile`
shows which covariate was varied.

Every prediction is given for **two kinds of density**, shown in the
column `Type`:

| `Type` | What it is | Use it for |
|----|----|----|
| `"typical"` | Density of a *typical camera*: the camera-level (and transect-level) random effects are set to zero. This is the definition of `density` in `$summary_result`. | Comparing covariate values, years or transects (differences and ratios). |
| `"average"` | *Mean* density over cameras: `typical` × exp(σ²/2), where σ is the standard deviation of the camera-level random effect (`sigma_camera_density`; the transect-level one is added when no transect is given). | The mean density of an area (density × area = number of animals), and comparison with densities from other studies. |

Why do the two differ? Cameras differ in how many animals they record
(animal trails, local habitat, …), and these differences multiply the
expected number of videos. A few cameras with very high counts raise the
mean, but not the typical camera, which is the one in the middle on the
log scale. For example, if five cameras record 0.25, 0.5, 1, 2 and 4
times the expected number of videos, the typical camera records 1 time,
whereas the mean is 1.55 times. The larger the variation among cameras,
the larger the gap: exp(σ²/2) is 1.05 for σ = 0.3 and 1.65 for σ = 1. In
the example data σ ≈ 1.0, so `"average"` is about 1.65 times
`"typical"`.

``` r
subset(result_cov$summary_prediction, Profile == "x2")
```

    #> # A tibble: 6 × 10
    #>   Species       x1 x2    Profile Type     mean    sd lower median upper
    #>   <chr>      <dbl> <chr> <chr>   <chr>   <dbl> <dbl> <dbl>  <dbl> <dbl>
    #> 1 SP01    -0.00208 A     x2      typical  4.35 1.05   2.59   4.26  6.60
    #> 2 SP01    -0.00208 A     x2      average  7.43 1.93   4.48   7.20 11.8 
    #> 3 SP01    -0.00208 B     x2      typical  7.96 1.65   5.16   7.82 11.5 
    #> 4 SP01    -0.00208 B     x2      average 13.6  3.15   8.87  13.1  21.1 
    #> 5 SP01    -0.00208 C     x2      typical  4.13 0.876  2.63   4.06  6.05
    #> 6 SP01    -0.00208 C     x2      average  7.06 1.67   4.48   6.83 10.7 
    #> # Type: typical = density of a typical camera (camera/transect random effects = 0);
    #> #       average = mean density over cameras (typical * exp(sigma^2 / 2)). See ?predict.ResultDensity

To obtain the density at **specific covariate values** (original scale),
use `predict()` on the result, or give the values in advance with the
`newdata_density` argument of `bayes_rest()`. No re-estimation is
needed:

``` r
predict(result_cov, newdata = data.frame(x1 = c(-1, 0, 1), x2 = "A"))
```

    #> # A tibble: 6 × 9
    #>   Species    x1 x2    Type     mean    sd lower median upper
    #>   <chr>   <dbl> <chr> <chr>   <dbl> <dbl> <dbl>  <dbl> <dbl>
    #> 1 SP01       -1 A     typical  2.56 0.653  1.48   2.49  3.98
    #> 2 SP01       -1 A     average  4.36 1.17   2.54   4.20  7.03
    #> 3 SP01        0 A     typical  4.36 1.05   2.60   4.27  6.60
    #> 4 SP01        0 A     average  7.44 1.94   4.48   7.21 11.8 
    #> 5 SP01        1 A     typical  7.55 2.21   4.10   7.29 12.3 
    #> 6 SP01        1 A     average 12.9  4.10   7.03  12.2  22.4 
    #> # Type: typical = density of a typical camera (camera/transect random effects = 0);
    #> #       average = mean density over cameras (typical * exp(sigma^2 / 2)). See ?predict.ResultDensity

The result is a tibble, so it can be plotted directly:

``` r
library(ggplot2)

pred <- predict(result_cov, newdata = data.frame(x1 = seq(-2, 2, length.out = 50), x2 = "A"))

ggplot(pred, aes(x = x1, colour = Type, fill = Type)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, colour = NA) +
  geom_line(aes(y = mean)) +
  labs(x = "x1", y = "Density (individuals per km²)") +
  theme_bw()
```

#### Mean density of the study area

With `average = TRUE`, the predicted densities are averaged over the
rows of `newdata` for each posterior draw, so the uncertainty is carried
over. Without `newdata`, the average is taken over the cameras used in
the estimation (each with its own covariates and transect):

``` r
predict(result_cov, average = TRUE)
```

    #> # A tibble: 2 × 8
    #>   Species     n Type     mean    sd lower median upper
    #>   <chr>   <int> <chr>   <dbl> <dbl> <dbl>  <dbl> <dbl>
    #> 1 SP01      100 typical  6.60 0.946  4.92   6.55  8.57
    #> 2 SP01      100 average 11.1  1.94   8.19  10.8  15.5 
    #> # Type: typical = density of a typical camera (camera/transect random effects = 0);
    #> #       average = mean density over cameras (typical * exp(sigma^2 / 2)). See ?predict.ResultDensity

For `SP01`, the true mean density of the 100 camera locations is 10.2
individuals per km² (`density_station` in `data-raw/DATASET.R`). The
`"average"` estimate, 11.1 (95% credible interval 8.2–15.5), is
consistent with this value, whereas the `"typical"` density (6.6) is
lower, as explained above. Use `by` to average within groups, for
example `predict(result_cov, average = TRUE, by = "x2")`.

If you need the mean density of an area larger than what the cameras
represent, give the covariate values of the whole area (e.g., of all
grid cells) as `newdata`:

``` r
predict(result_cov, newdata = area_covariates, average = TRUE, type = "average")
```

Two points to keep in mind:

- The mean over an area is **not** the density at the mean covariate
  value, because the effect of a covariate is exponential. Average the
  predictions over the covariate values of the area, as above, rather
  than predicting once at their mean.
- The result is the mean density of the places that the covariate values
  represent. If the cameras were placed in a narrow part of the area,
  the covariate values of the rest of the area may lie outside the range
  sampled by the cameras, and the result is an extrapolation.

How to read the predictions:

- In the example data, the density of `SP01` is multiplied by exp(0.5) ≈
  1.65 per unit of `x1` (see “Example datasets”). The estimated
  coefficient of `x1` is 0.54 (95% credible interval 0.29–0.80;
  `MCMCvis::MCMCsummary(result_cov$samples, params = "beta_density")`),
  i.e., density at `x1 = 1` is about 1.7 times that at `x1 = 0`
  (1.3–2.2), for both types. The coefficient of `x2 = "B"` is estimated
  with a wide interval (0.61; 0.07–1.23; true 0.3).
- Covariates must be given on their original scale; standardization used
  during estimation is handled internally. Formulas with data-dependent
  transformations such as `poly()` or `scale()` are not supported (use
  `I()` or `log()`).
- `$summary_prediction` is `NULL` when the density model has no
  covariates (`predict(result)` still returns both types). Results
  estimated with older versions of ctrest do not contain the information
  needed by `predict()` and must be re-estimated.

------------------------------------------------------------------------

## Stage 5: Estimate density — RAD-REST model

The RAD-REST model extends REST by explicitly modelling the number of
animal passes **per video clip** using a count distribution. This
requires station data formatted with `model = "RAD-REST"` (which retains
per-video counts) and adds `formula_enter` to specify covariates on the
mean number of passes per video.

First, compute camera trapping effort from the RAD-REST formatted
station data:

``` r
station_effort_rad <- add_effort(
  detection_data         = detection_data,
  station_data_formatted = station_data_rad,
  col_name_station       = "Station",
  col_name_datetime      = "DateTime",
  col_name_term          = "Term"
)
```

Then run the model:

``` r
result_rad <- bayes_rest(
  formula_stay        = Stay ~ 1,
  formula_density     = ~ 1,
  formula_enter       = ~ 1,             # covariates on mean passes per video
  station_effort_data = station_effort_rad,
  stay_data           = stay_data,
  activity_data       = activity_data,
  activity_estimation = "kernel",
  stay_family         = "lognormal",
  focal_area          = 1.96,
  iter                = 5000,
  warmup              = 1000,
  chains              = 3,
  thin                = 2,
  model               = "RAD-REST",
  all_comb            = FALSE,
  target_species      = "SP01"
)
```

### Interpreting the output

``` r
print(result_rad)
```

The output structure is identical to the REST model. The key addition
is:

- **`mean_pass`** — posterior mean of the mean number of passes per
  video clip (RAD-REST only).
- **`density`** (individuals per km²) — computed via the same formula as
  REST; units and interpretation are unchanged.

------------------------------------------------------------------------

## Standalone activity estimation

You can also estimate activity patterns independently of density using
`bayes_activity()`. This is useful for comparing activity patterns
across species or seasons, or for quick checks before running the full
model.

``` r
act_result <- bayes_activity(
  activity_data  = activity_data,
  C              = 10,       # maximum number of von Mises components
  iter           = 5000,
  warmup         = 1000,
  chains         = 3,
  thin           = 2,
  target_species = "SP01"
)
#> Compiling the model. This may take a moment...
#> Running MCMC sampling. Please wait...
#> Estimation is finished!
```

Print a text summary (no plot):

``` r
printResultActivity(act_result, plot = FALSE, bw_adj = 1.0)
#> 
#> === ctrest: Activity estimation ===
#> Species: SP01
#> 
#> --- Activity proportion ---
#> # A tibble: 1 × 9
#>   Variable             mean     sd lower median upper  Rhat n.eff     cv
#>   <chr>               <dbl>  <dbl> <dbl>  <dbl> <dbl> <dbl> <dbl>  <dbl>
#> 1 activity_proportion 0.392 0.0179 0.360  0.391 0.429     1  2911 0.0457
#> 
#> --- Convergence ---
#>   All 1 monitored parameter(s): Rhat <= 1.1.
#> 
#> --- Bayesian p-value ---
#>   1.000  (model fit appears poor)
#> 
#> Note: Full MCMC samples : $samples
#>       Long-format samples: $tidy_samples
#>       Activity curve data: $activity_curve
#>       Trace plots        : MCMCvis::MCMCtrace(x$samples)
```

Print a summary with the activity curve plot:

``` r
printResultActivity(act_result, plot = TRUE, bw_adj = 1.0)
#> 
#> === ctrest: Activity estimation ===
#> Species: SP01
#> 
#> --- Activity proportion ---
#> # A tibble: 1 × 9
#>   Variable             mean     sd lower median upper  Rhat n.eff     cv
#>   <chr>               <dbl>  <dbl> <dbl>  <dbl> <dbl> <dbl> <dbl>  <dbl>
#> 1 activity_proportion 0.392 0.0179 0.360  0.391 0.429     1  2911 0.0457
#> 
#> --- Convergence ---
#>   All 1 monitored parameter(s): Rhat <= 1.1.
#> 
#> --- Bayesian p-value ---
#>   1.000  (model fit appears poor)
#> 
#> Note: Full MCMC samples : $samples
#>       Long-format samples: $tidy_samples
#>       Activity curve data: $activity_curve
#>       Trace plots        : MCMCvis::MCMCtrace(x$samples)
```

![](README_files/figure-gfm/print-activity-plot-1.png)<!-- -->

The plot shows: - **Blue ribbon**: 95% credible interval of the
posterior activity density. - **Blue line**: Posterior mean activity
density. - **Dashed grey line**: Non-parametric kernel density estimate
for comparison. - **Rug**: Raw detection times.

The activity proportion (probability that the animal is active at a
random moment) is reported in `$summary_result`.

------------------------------------------------------------------------

## Multi-species density estimation

`bayes_rest_multi()` estimates density for several species
simultaneously using a **hierarchical model** in which species-level
random effects are shared across species, stabilising estimates for rare
species.

``` r
result_multi <- bayes_rest_multi(
  formula_stay        = Stay ~ 1,
  formula_density     = ~ 1,
  formula_enter       = ~ 1,
  station_effort_data = station_effort_rad,   # RAD-REST format
  stay_data           = stay_data,
  activity_data       = activity_data,
  activity_estimation = "kernel",
  stay_family         = "lognormal",
  focal_area          = 1.96,
  iter                = 5000,
  warmup              = 1000,
  chains              = 3,
  thin                = 4,
  model               = "RAD-REST",
  target_species      = c("SP01", "SP02", "SP03")
)
#> Compiling the model. This may take a moment...
#> Running MCMC sampling. Please wait...
#> Estimation is finished!
#> Species-wise block samplers (RW_block) used: 3 per chain.
print(result_multi)
#> 
#> === ctrest: Density estimation ===
#> Species    : SP01, SP02, SP03
#> Model      : RAD-REST
#> Stay family: lognormal
#> 
#> --- Model comparison (WAIC) ---
#>   WAIC: 11918.54
#> 
#> --- Posterior estimates ---
#> # A tibble: 9 × 11
#>   Species Station Variable     mean     sd lower median upper  Rhat n.eff     cv
#>   <chr>   <chr>   <chr>       <dbl>  <dbl> <dbl>  <dbl> <dbl> <dbl> <dbl>  <dbl>
#> 1 SP01    All     density[1]  6.22  0.742  4.93   6.17  7.82   1.05   204 0.119 
#> 2 SP02    All     density[2]  5.62  0.709  4.27   5.61  7.07   1.1    179 0.126 
#> 3 SP03    All     density[3]  1.71  0.261  1.26   1.69  2.26   1      496 0.153 
#> 4 SP01    All     mean_stay[… 3.91  0.0924 3.73   3.91  4.10   1.01  1631 0.0236
#> 5 SP02    All     mean_stay[… 4.04  0.0948 3.86   4.03  4.23   1.01  1669 0.0235
#> 6 SP03    All     mean_stay[… 4.02  0.184  3.66   4.02  4.41   1.01  1550 0.0457
#> 7 SP01    All     mean_pass[… 0.952 0.0427 0.873  0.949 1.04   1.01  1027 0.0449
#> 8 SP02    All     mean_pass[… 0.881 0.0448 0.792  0.882 0.967  1      592 0.0508
#> 9 SP03    All     mean_pass[… 0.944 0.0615 0.834  0.940 1.08   1     1136 0.0651
#> 
#> --- Convergence ---
#>   All 9 monitored parameter(s): Rhat <= 1.1.
#> 
#> --- Station-level density  [density * exp(camera RE)] ---
#>  Species Station Variable      mean       sd      lower    median     upper
#>     SP01   ST001  density  3.580319 1.690778  1.2147464  3.270163  7.721753
#>     SP01   ST002  density 10.229026 3.040011  5.2242019  9.847465 16.879031
#>     SP01   ST003  density 10.190038 3.070510  5.1429210  9.898099 17.053574
#>     SP01   ST004  density  5.885612 2.201276  2.4547843  5.631483 11.052868
#>     SP01   ST005  density  6.711383 2.407812  2.8183120  6.412749 11.968530
#>     SP01   ST006  density 10.196458 3.054267  5.1873438  9.889976 17.025443
#>     SP01   ST007  density 16.319156 3.965102  9.7561576 15.889587 25.346839
#>     SP01   ST008  density  3.522341 1.781791  1.0296257  3.197971  7.780715
#>     SP01   ST009  density  2.490674 1.417347  0.5872231  2.190098  5.798063
#>     SP01   ST010  density  6.751199 2.386060  3.0713758  6.482494 12.297418
#>     SP01   ST011  density  5.211300 2.404183  1.6869686  4.819458 10.852680
#>     SP01   ST012  density  2.125084 1.167034  0.5097338  1.891361  4.903542
#>     SP01   ST013  density 18.497164 4.737910 10.4597224 18.021704 28.787374
#>     SP01   ST014  density  2.763690 1.634171  0.6389767  2.428666  6.722600
#>     SP01   ST015  density 13.218670 3.705122  6.9908910 12.923540 21.386235
#>   ... [285 more row(s)]. Full table: '$summary_station'.
#> 
#> Note: Full MCMC samples : $samples
#>       Long-format samples: $tidy_samples
#>       Station densities  : $summary_station
#>       Predicted density  : predict(x)  [typical and average density]
#>       Trace plots        : MCMCvis::MCMCtrace(x$samples)
```

The output structure is identical to `bayes_rest()`. Density estimates
for all species are returned in `$summary_result`.

### Covariates, species-specific effects and transect-level density

When covariates are included in `formula_density`, the effect of each
covariate also has a species-level random effect: each species has its
own coefficient, shrunk toward the coefficient shared by all species, so
species with few data borrow strength from the others. Add
`random_effect_density = "Transect"` to include transect-level random
intercepts (one for each species).

``` r
result_multi_cov <- bayes_rest_multi(
  formula_stay          = Stay ~ 1,
  formula_density       = ~ 1 + x1,
  formula_enter         = ~ 1,
  station_effort_data   = station_effort_rad,   # RAD-REST format
  stay_data             = stay_data,
  activity_data         = activity_data,
  random_effect_density = "Transect",
  activity_estimation   = "kernel",
  stay_family           = "lognormal",
  focal_area            = 1.96,
  iter                  = 15000,
  warmup                = 3000,
  chains                = 3,
  thin                  = 8,
  model                 = "RAD-REST",
  target_species        = c("SP01", "SP02", "SP03")
)
```

`$summary_prediction` and `predict()` return species-specific densities
predicted from the covariates, for both types of density (see “Density
predicted from covariates” above). `species =` restricts the species:

``` r
predict(result_multi_cov, newdata = data.frame(x1 = c(-1, 0, 1)), species = "SP01")
```

    #> # A tibble: 6 × 8
    #>   Species    x1 Type     mean    sd lower median upper
    #>   <chr>   <dbl> <chr>   <dbl> <dbl> <dbl>  <dbl> <dbl>
    #> 1 SP01       -1 typical  3.82 0.650  2.60   3.78  5.17
    #> 2 SP01       -1 average  5.70 0.992  3.94   5.62  7.84
    #> 3 SP01        0 typical  6.18 0.898  4.58   6.11  8.09
    #> 4 SP01        0 average  9.23 1.40   6.82   9.10 12.4 
    #> 5 SP01        1 typical 10.1  1.67   7.18   9.94 13.8 
    #> 6 SP01        1 average 15.1  2.62  10.7   14.8  21.0 
    #> # Type: typical = density of a typical camera (camera/transect random effects = 0);
    #> #       average = mean density over cameras (typical * exp(sigma^2 / 2)). See ?predict.ResultDensity

The species-specific coefficients of `x1` are in `$summary_result`
(`Variable = "coef_density[2] (x1)"`): 0.48 (95% credible interval
0.32–0.65), 0.50 (0.33–0.68) and 0.39 (0.16–0.58) for `SP01`, `SP02` and
`SP03`, close to the true values (0.50, 0.51 and 0.38).

**Mean density of the study area.** Averaging over the cameras of the
estimation (or over the covariate values of any area, see above) gives
the species-specific mean density:

``` r
predict(result_multi_cov, average = TRUE)
```

    #> # A tibble: 6 × 8
    #>   Species     n Type     mean    sd lower median upper
    #>   <chr>   <int> <chr>   <dbl> <dbl> <dbl>  <dbl> <dbl>
    #> 1 SP01      100 typical  7.06 0.807  5.62   6.98  8.81
    #> 2 SP01      100 average  9.99 1.19   7.99   9.87 12.7 
    #> 3 SP02      100 typical  6.68 0.793  5.26   6.66  8.33
    #> 4 SP02      100 average  9.46 1.15   7.43   9.39 12.0 
    #> 5 SP03      100 typical  1.94 0.281  1.45   1.92  2.56
    #> 6 SP03      100 average  2.75 0.398  2.06   2.71  3.63
    #> # Type: typical = density of a typical camera (camera/transect random effects = 0);
    #> #       average = mean density over cameras (typical * exp(sigma^2 / 2)). See ?predict.ResultDensity

The `"average"` estimates (10.0, 9.5 and 2.8) are close to the true mean
densities of the 100 camera locations (10.2, 9.9 and 2.8), whereas the
`"typical"` densities are about 30% lower.

**Transect-level density.** `$summary_transect` is returned only when
the density model has no covariates. When it has covariates, add the
transect column to `newdata`: the transect effect of each row is then
included in the prediction. Give the covariate values at which each
transect should be evaluated, for example the transect mean:

``` r
transect_x1 <- aggregate(x1 ~ Transect, data = station_data, FUN = mean)

predict(result_multi_cov, newdata = transect_x1, species = "SP01", type = "average")
```

    #> # A tibble: 10 × 9
    #>    Species Transect      x1 Type     mean    sd lower median upper
    #>    <chr>   <chr>      <dbl> <chr>   <dbl> <dbl> <dbl>  <dbl> <dbl>
    #>  1 SP01    TR01      0.0986 average  9.06  2.06  5.68   8.81  13.7
    #>  2 SP01    TR02      0.340  average  9.93  2.33  6.10   9.65  15.2
    #>  3 SP01    TR03     -0.248  average  8.18  1.96  5.08   7.91  12.7
    #>  4 SP01    TR04     -0.273  average  6.93  1.70  4.20   6.71  10.8
    #>  5 SP01    TR05     -0.141  average  9.33  2.17  5.90   9.04  14.2
    #>  6 SP01    TR06      0.0584 average  9.04  2.08  5.60   8.81  13.8
    #>  7 SP01    TR07     -0.130  average  9.71  2.38  6.03   9.36  15.2
    #>  8 SP01    TR08      0.345  average  9.94  2.30  6.16   9.72  15.2
    #>  9 SP01    TR09     -0.134  average  7.91  1.86  4.72   7.74  12.1
    #> 10 SP01    TR10      0.0629 average  9.54  2.14  6.09   9.32  14.4
    #> # Type: typical = density of a typical camera (camera/transect random effects = 0);
    #> #       average = mean density over cameras (typical * exp(sigma^2 / 2)). See ?predict.ResultDensity

Notes:

- The transect effect is shared by all covariate values (there is no
  interaction between transect and covariates).

- `predict()` returns posterior summaries. For other combinations of
  transects or species, use `average = TRUE` and `by` with a `newdata`
  that has the grouping column (for example a habitat type). For
  quantities that combine several species or transects (e.g., biomass =
  density × body mass, summed over species), use `draws = TRUE` to get
  the posterior draws instead of the summaries, compute the quantity
  draw by draw and summarize it afterwards. The draws are joint across
  species and transects (the same posterior draw is used for all of
  them); `n_draws` returns a random subset:

  ``` r
  d <- predict(result_multi_cov, newdata = transect_x1, type = "average",
               draws = TRUE, n_draws = 500)
  # columns: Species, Transect, x1, Type, draw, density
  ```

- In `bayes_rest_multi()`, the data inform only the sum of the common
  intercept and the species-level intercept, not each of them, so Rhat
  of `beta_density[1]` and `species_effect_density[, 1]` can be large
  even when the predicted densities have converged. Check the
  convergence of the quantities in `$summary_result`.

------------------------------------------------------------------------

## State-space model: density trends in multi-year surveys

When cameras run for many months or years, a single density for the
whole survey is rarely what you want. `format_ssm_data()` and
`bayes_rest_ssm()` fit a **state-space** version of the REST or RAD-REST
model that estimates the density in every period (monthly by default),
the growth rate between periods and, for surveys that cover more than
one year, the seasonal variation in the detection rate.

    detection_data ──┬── format_ssm_data() ──▶ bayes_rest_ssm() ──▶ print() / plot()
    station_data   ──┘

The model has two parts:

- **State process.** The log density of each group of stations (for
  example each municipality; a single group if none is given) follows a
  random walk over the periods (`rw_order = 1`) or a random walk on the
  growth rate, which gives a smoother, locally linear trend
  (`rw_order = 2`).
- **Observation process.** The number of detections of a station in a
  period follows the REST (or RAD-REST) equation — density × focal area
  × effort × activity level / mean staying time (/ mean number of passes
  per video) — multiplied by a **seasonal effect** of the calendar month
  (or season) and a station random effect (centred within each group, so
  that the trend is the density of a typical station of the group). The
  seasonal effects sum to zero over the year and are shared across
  years, so they absorb the periodic variation in detectability
  (movement, range use, behaviour) and the density trend is free of
  seasonality. Counts are negative binomial by default.

The mean staying time, the activity level and (RAD-REST) the mean number
of passes per video can be estimated once for the whole survey or
separately by season, month, year, period or group (see “Choosing the
unit of the auxiliary parameters” below).

### Example data

`ssm_detection_data` and `ssm_station_data` are a simulated three-year
survey (April 2022 to March 2025) of 20 cameras in two cities, in the
same format as `detection_data` and `station_data`:

``` r
head(ssm_detection_data)
#> # A tibble: 6 × 7
#>   Station DateTime            Term   Species      y  Stay  Cens
#>   <chr>   <dttm>              <chr>  <chr>    <int> <dbl> <dbl>
#> 1 ST01    2022-04-05 14:00:00 term01 Surveyor    NA  NA      NA
#> 2 ST01    2022-04-06 18:50:48 term01 SP01         0   7.6     0
#> 3 ST01    2022-04-15 17:48:25 term01 SP01         0  11.6     0
#> 4 ST01    2022-04-19 18:22:25 term01 SP01         0   2.7     0
#> 5 ST01    2022-04-24 22:08:03 term01 SP01         1   6.2     0
#> 6 ST01    2022-04-27 07:08:35 term01 SP01         0  11       0
head(ssm_station_data)
#> # A tibble: 6 × 2
#>   Station City 
#>   <chr>   <chr>
#> 1 ST01    CityA
#> 2 ST02    CityA
#> 3 ST03    CityA
#> 4 ST04    CityA
#> 5 ST05    CityA
#> 6 ST06    CityA
```

The cameras were visited every two months (`Term`), and the rows with
`Species == "Surveyor"` mark the start and the end of every operation
session. For `SP01`, the species of the example, the true density
declines in CityA from 15 to about 9 individuals / km² and increases in
CityB from 8 to about 12.5; the detection rate peaks in October
(seasonal effect +0.35 on the log scale) and is lowest in April (−0.35);
the mean staying time is 6 s; and from April 2023 on the passes were
judged for only half of the videos (`y = NA` for the others), as in a
RAD-REST survey. See `?ssm_detection_data` for all values and
`data-raw/DATASET_SSM.R` for the code that generated the data.

### Stage 1: Format the data

`format_ssm_data()` turns the tidy detection records into the
period-by-station table used by the model:

``` r
ssm_data <- format_ssm_data(
  detection_data = ssm_detection_data,
  station_data   = ssm_station_data,
  target_species = "SP01",
  model          = "RAD-REST",   # or "REST"
  col_name_term  = "Term",       # sessions: first to last record within each term
  group          = "City",       # separate density trend for each city
  period_months  = 1             # monthly periods
)
#> 1398 of 4175 video(s) of 'SP01' have NA passes (not judged): counted in N but not in y_0, y_1, ...
print(ssm_data)
#> 
#> === ctrest: data for the state-space model ===
#> Species       : SP01
#> Model         : RAD-REST
#> Periods       : 36 periods of 1 month(s), 2022-04 to 2025-03 (12 seasons per year)
#> Stations      : 20
#> Groups (City): CityA (10), CityB (10)
#> Effort        : 19692.6 camera-days in 692 station-periods (first and last detection record of each station within each term)
#> Videos        : 4175 in total, 2777 judged (pass classes: y_0, y_1, y_2, y_3)
#> Staying times : 4175 (57 censored)
#> Activity      : 4137 independent detections (indep_time = 30 min)
#> 
#> Components: $count, $stay, $activity, $periods, $stations, $sessions
```

| Argument | Role |
|----|----|
| `model` | `"REST"` (total number of passes per period) or `"RAD-REST"` (number of videos and the distribution of the passes per video; `y = NA` allowed) |
| `period_months` | Length of a period in months: 1, 2, 3, 4, 6 or 12. Periods are aligned with the calendar year (quarters start in January, April, July and October) |
| `group` | Column of `station_data` that assigns the stations to groups with their own density trend (optional) |
| `effort_data` | Table of the camera operation sessions (`Station`, `Start`, `End`; one row per session). Without it, each session runs from the first to the last record of the station within each `col_name_term` |
| `indep_time` | Independence interval (minutes) used for the activity data (default 30) |

The effort of a station in a period is the overlap (in days) between the
period and the operation sessions of the camera, so a camera that failed
in the middle of a month contributes only the days it actually worked.
Station-periods without effort are dropped. If you keep a table of the
deployment and collection dates of your cameras, pass it as
`effort_data` instead of relying on the detection records:

``` r
sessions <- data.frame(
  Station = c("ST01", "ST01", "ST02"),
  Start   = c("2022-04-01 12:00:00", "2022-06-02 10:30:00", "2022-04-01 15:00:00"),
  End     = c("2022-06-02 10:00:00", "2022-08-01 11:00:00", "2022-07-20 09:00:00")
)
ssm_data2 <- format_ssm_data(
  detection_data = ssm_detection_data,
  station_data   = ssm_station_data,
  target_species = "SP01",
  model          = "RAD-REST",
  effort_data    = sessions,
  group          = "City"
)
```

### Stage 2: Fit the model

``` r
result_ssm <- bayes_rest_ssm(
  ssm_data,
  focal_area     = 2.5,          # focal area in m²
  stay_family    = "lognormal",  # "lognormal", "gamma", "weibull" or "exponential"
  stay_group     = "Season",     # mean staying time by calendar month
  activity_group = "Season",     # activity level by calendar month
  enter_group    = NULL,         # one pass distribution for the whole survey (RAD-REST only)
  seasonal       = NULL,         # NULL: seasonal effects when the survey covers > 1 year
  rw_order       = 1,            # 1: random walk on log density; 2: on the growth rate
  station_effect = TRUE,         # station-level random effects
  obs_family     = "negbin",     # or "poisson"
  iter           = 5000,
  warmup         = 1000,
  chains         = 3,
  thin           = 2
)
#> Running MCMC sampling for the state-space RAD-REST model (36 period(s), 20 station(s)). Please wait...
#> Estimation finished!
```

### Interpreting the output

``` r
print(result_ssm)
#> 
#> === ctrest: State-space density estimation ===
#> Species      : SP01
#> Model        : RAD-REST (state-space)
#> Counts       : negative binomial
#> Stay family  : lognormal (by Season)
#> Activity     : kernel estimate (by Season)
#> Passes       : cumulative-logit model (one value for the whole survey)
#> Trend        : first-order random walk on log density (RW1), separate for each City (2 groups)
#> Seasonal     : 12 seasonal effects on the detection rate (sum to zero)
#> Station RE   : yes
#> Periods      : 36 x 1 month(s), 2022-04 to 2025-03; 20 station(s), 692 station-periods
#> WAIC         : 24615.39
#> 
#> --- Density by period (individuals / km2) ---
#>   Period  City  mean    sd   2.5%   50% 97.5% Rhat
#>  2022-04 CityA 13.35 1.432 10.810 13.27 16.41    1
#>  2022-05 CityA 13.19 1.301 10.890 13.13 15.92    1
#>  2022-06 CityA 13.17 1.235 10.960 13.10 15.81    1
#>  2022-07 CityA 13.31 1.231 11.140 13.24 15.97    1
#>  2022-08 CityA 13.48 1.265 11.240 13.37 16.29    1
#>  2022-09 CityA 13.18 1.200 11.070 13.10 15.70    1
#>  2022-10 CityA 12.94 1.160 10.880 12.88 15.41    1
#>  2022-11 CityA 12.59 1.128 10.600 12.53 15.01    1
#>  2022-12 CityA 12.04 1.074 10.070 11.99 14.30    1
#>  2023-01 CityA 11.87 1.055  9.894 11.83 14.05    1
#>  2023-02 CityA 11.77 1.056  9.781 11.72 14.00    1
#>  2023-03 CityA 11.42 1.037  9.457 11.37 13.57    1
#>  2023-04 CityA 11.25 1.024  9.310 11.23 13.35    1
#>  2023-05 CityA 11.14 1.016  9.257 11.13 13.25    1
#>  2023-06 CityA 11.15 1.010  9.297 11.11 13.26    1
#>   ... [57 more row(s)]. Full table: '$summary_density'.
#>   Growth rate (change in log density per period): '$summary_growth'. Plot: plot(x).
#> 
#> --- Seasonal effects on the detection rate (log scale, sum to zero) ---
#>  Season Months      mean      sd     2.5%       50%    97.5% Rhat
#>       1    Jan -0.051910 0.07111 -0.18910 -0.052730  0.08776    1
#>       2    Feb -0.193100 0.07686 -0.34370 -0.193400 -0.04159    1
#>       3    Mar -0.253100 0.08133 -0.41500 -0.254100 -0.09291    1
#>       4    Apr -0.205400 0.07783 -0.36190 -0.204600 -0.05254    1
#>       5    May -0.142500 0.08265 -0.30830 -0.140800  0.01711    1
#>       6    Jun -0.130400 0.07334 -0.27780 -0.129700  0.01088    1
#>       7    Jul -0.006551 0.07214 -0.14770 -0.006313  0.13550    1
#>       8    Aug  0.202600 0.06898  0.07020  0.202000  0.33900    1
#>       9    Sep  0.239200 0.07228  0.09528  0.238800  0.38240    1
#>      10    Oct  0.202100 0.06619  0.07617  0.200400  0.33340    1
#>      11    Nov  0.313100 0.07120  0.17550  0.313400  0.45400    1
#>      12    Dec  0.025790 0.06799 -0.10930  0.025830  0.15910    1
#> 
#> --- Mean staying time (s) and mean number of passes ---
#>  parameter level   mean      sd   2.5%    50%  97.5% Rhat
#>  mean_stay     1 5.9280 0.11460 5.6860 5.9320 6.1520    1
#>  mean_stay     2 5.9840 0.12590 5.7610 5.9750 6.2770    1
#>  mean_stay     3 6.0410 0.14940 5.8130 6.0140 6.3980    1
#>  mean_stay     4 6.0090 0.13210 5.7880 5.9930 6.3210    1
#>  mean_stay     5 5.8920 0.13280 5.5890 5.9070 6.1260    1
#>  mean_stay     6 5.9690 0.12130 5.7310 5.9630 6.2360    1
#>  mean_stay     7 5.9930 0.12070 5.7830 5.9810 6.2700    1
#>  mean_stay     8 5.9820 0.11050 5.7790 5.9740 6.2280    1
#>  mean_stay     9 5.8710 0.12140 5.5940 5.8850 6.0770    1
#>  mean_stay    10 5.9510 0.10570 5.7420 5.9500 6.1680    1
#>  mean_stay    11 5.9630 0.10710 5.7610 5.9590 6.1900    1
#>  mean_stay    12 5.8500 0.12890 5.5600 5.8660 6.0590    1
#>  mean_pass   all 0.8647 0.04938 0.7717 0.8632 0.9672    1
#> 
#> --- Activity level (kernel estimate, fixed) ---
#>  Season n_detections activity_proportion    source
#>       1          338           0.4767996 estimated
#>       2          257           0.4172383 estimated
#>       3          238           0.4453393 estimated
#>       4          252           0.4186553 estimated
#>       5          208           0.3886892 estimated
#>       6          292           0.4332636 estimated
#>       7          329           0.4608996 estimated
#>       8          438           0.4206440 estimated
#>       9          416           0.4187936 estimated
#>      10          489           0.4716984 estimated
#>      11          440           0.4289942 estimated
#>      12          440           0.5033084 estimated
#> 
#> --- Other parameters ---
#>         parameter     mean       sd      2.5%      50%    97.5% Rhat
#>         beta_stay  1.59900 0.011720  1.576000  1.59900  1.62200 1.00
#>       cutpoint[1] -0.30930 0.111000 -0.533200 -0.30630 -0.09847 1.00
#>       cutpoint[2]  1.34700 0.133000  1.084000  1.34700  1.61000 1.00
#>       cutpoint[3]  2.44200 0.184800  2.086000  2.43600  2.81600 1.00
#>        sigma_proc  0.05236 0.018010  0.026450  0.04923  0.09776 1.01
#>      sigma_season  0.23670 0.068060  0.136600  0.22620  0.39910 1.00
#>     sigma_station  0.40300 0.081980  0.281300  0.38990  0.59850 1.02
#>  sigma_stay_group  0.02022 0.014230  0.000997  0.01808  0.05320 1.00
#>       theta_enter 17.56000 3.536000 11.540000 17.25000 25.34000 1.01
#>         theta_obs  8.38300 1.176000  6.370000  8.27900 10.98000 1.00
#>        theta_stay  0.60780 0.006664  0.594900  0.60780  0.62110 1.00
#>   sigma_proc: sd of the random walk; sigma_station: sd of the station effects;
#>   sigma_season: sd of the seasonal effects;
#>   theta_obs: dispersion of the negative binomial (larger = closer to Poisson).
#> 
#> --- Convergence ---
#>   All 108 monitored parameter(s): Rhat <= 1.1.
#> 
#> Note: Full MCMC samples : $samples
#>       Long-format samples: $tidy_samples
#>       Density by period  : $summary_density   (plot(x))
#>       Growth rate        : $summary_growth    (plot(x, what = "growth"))
#>       Seasonal effects   : $summary_seasonal  (plot(x, what = "seasonal"))
#>       Station effects    : $summary_station
#>       Trace plots        : MCMCvis::MCMCtrace(x$samples)
```

- **Density by period** — posterior mean, sd and 95 % credible interval
  of the density (individuals / km²) of each group in each period, free
  of the seasonal variation in detectability. The full table is
  `$summary_density`; the growth rates (change in log density from the
  previous period) are in `$summary_growth`.
- **Seasonal effects** — the effect of each calendar month (or season)
  on the detection rate, on the log scale: a value of 0.3 means exp(0.3)
  ≈ 1.35 times more detections than the yearly average at the same
  density. They sum to zero (`$summary_seasonal`).
- **Mean staying time / mean passes** — one value per level of
  `stay_group` and `enter_group` (`$summary_params`).
- **Activity level** — the kernel estimate for each level of
  `activity_group`, with the number of detections it is based on
  (`$summary_activity`). Levels with fewer than 20 detections use the
  pooled estimate.
- **Other parameters** — `sigma_proc`, the standard deviation of the
  random-walk increments (how fast the density can change between
  periods); `sigma_season` and `sigma_station`, the spread of the
  seasonal and station effects; `theta_obs`, the dispersion of the
  negative binomial (small values = much extra variation between
  station-periods); `sigma_stay_group` and `sigma_enter`, the spread of
  the group-specific staying time and pass parameters.
- **Convergence** — Rhat of all monitored parameters. The density states
  of a long series mix more slowly than the other parameters; increase
  `iter` if some Rhat are above 1.1.

### Plotting the results

``` r
plot(result_ssm)                      # density trend (median and 95% CI) by group
```

![](README_files/figure-gfm/plot-ssm-density-1.png)<!-- -->

``` r
plot(result_ssm, what = "seasonal")   # seasonal effects on the detection rate
```

![](README_files/figure-gfm/plot-ssm-seasonal-1.png)<!-- -->

``` r
plot(result_ssm, what = "growth")     # growth rate between periods
```

In this simulated example the true density declines from 15 to about 9
individuals / km² in CityA and increases from 8 to about 12.5 in CityB,
and the true seasonal effect is 0.35 × cos(2π (month − 10) / 12),
i.e. +0.35 in October and −0.35 in April. `plot()` returns a `ggplot`
object, so the figure can be modified in the usual way, e.g.
`plot(result_ssm) + ggplot2::scale_y_log10()`.

### Choosing the unit of the auxiliary parameters

`stay_group`, `activity_group` and `enter_group` decide in which unit
the mean staying time, the activity level and the mean number of passes
per video are estimated:

| Value | Meaning | Typical use |
|----|----|----|
| `NULL` | One value for the whole survey | Default; the quantity is not expected to change |
| `"Season"` | One value per position in the year (calendar month with monthly periods, quarter with quarterly periods), shared across years | Seasonal changes that repeat every year (e.g., activity pattern, staying time) |
| `"Month"` | One value per calendar month in which the period starts (identical to `"Season"` for monthly periods) | — |
| `"Year"` | One value per calendar year | Gradual changes over the years |
| `"Period"` | One value per period | Only with many records in every period |
| group column (e.g. `"City"`) | One value per group of stations | Differences between study areas |

The group-specific staying time scales and pass parameters have
hierarchical priors (random effects around a common value), so levels
with few records are pulled towards the overall estimate. The activity
level is a fixed kernel estimate (as with
`activity_estimation = "kernel"` in `bayes_rest()`) computed for each
level separately.

### REST or RAD-REST in the state-space model

The same rule as for a single survey applies: use `model = "RAD-REST"`
when the passes were judged for a subsample of the videos only. With
`model = "REST"`, videos whose number of passes is `NA` are dropped with
a warning, which biases the density downwards when they are frequent (as
for `SP01` in the example data from April 2023 on). `SP02` of the
example data has the passes of every video, so it can be analysed with
REST, here in quarterly periods with a smooth trend:

``` r
ssm_rest <- format_ssm_data(
  detection_data = ssm_detection_data,
  station_data   = ssm_station_data,
  target_species = "SP02",
  model          = "REST",
  col_name_term  = "Term",
  period_months  = 3             # quarterly periods (4 seasons per year)
)
result_rest_ssm <- bayes_rest_ssm(
  ssm_rest,
  focal_area = 2.5,
  rw_order   = 2,                # random walk on the growth rate
  iter       = 5000,
  warmup     = 1000,
  chains     = 3,
  thin       = 2
)
plot(result_rest_ssm)
```

------------------------------------------------------------------------

## Video subsampling for RAD-REST

If you collected REST-format data (passes counted for all videos) but
want to apply RAD-REST to a subsample, use `select_videos()` to draw a
balanced random subsample:

``` r
sampled <- select_videos(
  detection_data    = detection_data,
  col_name_species  = "Species",
  col_name_station  = "Station",
  col_name_datetime = "DateTime",
  N_sampled         = 100,        # total videos to select
  Indep_criteria    = 30,         # independence interval in minutes
  target_species    = "SP01",
  seed              = 42
)
```

The function samples videos evenly across stations to avoid
over-representing highly active locations.

------------------------------------------------------------------------

## Function reference

| Function | Purpose |
|----|----|
| `format_station_data()` | Aggregate pass counts per station; join covariates |
| `add_effort()` | Compute camera trapping effort (days) per station |
| `format_stay()` | Prepare staying time data with censoring |
| `format_activity()` | Convert datetimes to radians; filter independent detections |
| `select_videos()` | Balanced random subsample for RAD-REST |
| `bayes_stay_selection()` | Compare staying time distributions via WAIC |
| `bayes_rest()` | Bayesian density estimation for a single species |
| `bayes_rest_multi()` | Hierarchical Bayesian density estimation for multiple species |
| `bayes_activity()` | Standalone Bayesian activity pattern estimation |
| `predict.ResultDensity()` | Density predicted from the covariates (and transects) of a fitted density model; called via `predict()` |
| `print.ResultStay()` | Print staying time model selection summary; called via `print()` |
| `print.ResultDensity()` | Print density estimation summary; called via `print()` |
| `print.ResultActivity()` | Print activity estimation summary without plot; called via `print()` |
| `printResultActivity()` | Print activity summary and optionally plot the activity curve (`plot = TRUE/FALSE`) |
| `format_ssm_data()` | Period-by-station counts, effort, staying times and activity data for the state-space model |
| `bayes_rest_ssm()` | State-space REST / RAD-REST model: density in every period, growth rates and seasonal effects |
| `print.ResultSSM()` | Print the state-space model summary; called via `print()` |
| `plot.ResultSSM()` | Plot the density trend, the growth rates or the seasonal effects of a state-space model; called via `plot()` |

------------------------------------------------------------------------

## Tips

**My Rhat values are \> 1.1.** Increase `iter` (e.g., to 10 000) and/or
`chains` (e.g., to 4). Also check whether the model is identifiable —
highly correlated parameters or very sparse data can hinder convergence.

**MCMC compilation takes a long time.** This is normal for NIMBLE; the
model is compiled once per chain. Subsequent runs with the same model
structure are not faster, but you can reduce `warmup` for exploratory
runs.

**The activity proportion estimate seems unreasonably high or low.**
Check `$activity_curve`: if the estimated density curve has unrealistic
peaks (e.g., very narrow spikes), try reducing `C` (fewer mixture
components) or using `activity_estimation = "kernel"` instead.

**Density estimates differ between REST and RAD-REST.** This is expected
when the subsample is small. RAD-REST inference is consistent but has
wider uncertainty intervals. With large subsamples the two should agree.

**I want to convert density to abundance.** Multiply the mean density
(individuals / km²) by the area of your study region in km². Use the
`"average"` density of `predict()` (see “Density predicted from
covariates”), not `density` in `$summary_result`: the latter is the
density of a typical camera, which is lower than the mean when cameras
differ much.

**The predicted density is lower than I expected.** `"typical"` is the
density of a typical camera (camera-level random effect = 0), which is
lower than the mean density over cameras by exp(σ²/2), where σ is
`sigma_camera_density`. Compare `"average"` with your expectation.

**My cameras ran for many months or years and I want a trend, not a
single density.** Use the state-space model: `format_ssm_data()`
followed by `bayes_rest_ssm()` (see “State-space model: density trends
in multi-year surveys”). It estimates the density of every period and
separates the seasonal variation in detectability from the trend.

**Rhat of the density states in `bayes_rest_ssm()` is \> 1.1.** The
states of a long series mix more slowly than the other parameters.
Increase `iter` (e.g., to 10 000–20 000) and `warmup`. When the monthly
counts are sparse, longer periods (`period_months = 2` or `3`) or the
smoother trend of `rw_order = 2` also help.

------------------------------------------------------------------------

## References

Nakashima, Y., Fukasawa, K., & Samejima, H. (2018). Estimating animal
density without individual recognition using information derivable
exclusively from camera traps. *Journal of Applied Ecology*, 55(2),
735-744. <https://doi.org/10.1111/1365-2664.13059>

Nakashima, Y., Yajima, G., & Hongo, S. (2021). Estimating animal density
with camera traps: a practitioner’s guide of the REST model. *bioRxiv*.
<https://doi.org/10.1101/2021.05.18.444583>

Nakashima, Y., Yajima, G., & Matsuoka, R. (2026). Reducing data
processing effort in camera trap density estimation: Extending the REST
model by explicitly modelling animal detection processes. *Methods in
Ecology and Evolution*, 17(3), 850-862.
<https://doi.org/10.1111/2041-210x.70248>

Rowcliffe, J. M., Kays, R., Kranstauber, B., Carbone, C., & Jansen, P.
A. (2014). Quantifying levels of animal activity using camera trap data.
*Methods in Ecology and Evolution*, 5(11), 1170-1179.
<https://doi.org/10.1111/2041-210X.12278>\
\
