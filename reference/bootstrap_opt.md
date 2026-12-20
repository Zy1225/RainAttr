# Bootstrap Options

This function generates a list of settings controlling how two-level
bootstrap procedures are executed within
[`rain_attr`](https://zy1225.github.io/RainAttr/reference/rain_attr.md).

## Usage

``` r
bootstrap_opt(
  B_bootstrap = 10000,
  bootstrap_type = "PREB1",
  bootstrap_zero = TRUE,
  discretize_rain = TRUE,
  winsorize_individual_rain = TRUE,
  individual_rain_interval = c(100, 175),
  winsorize_total_rain = TRUE,
  total_rain_interval = c(6000, 60000),
  bootstrap_seed = NULL,
  bootstrap_parallel = FALSE,
  bootstrap_parallel_num_worker = max(1, parallel::detectCores() - 1, na.rm = TRUE),
  CI_level = 0.95,
  store_bootstrap_rain = FALSE
)
```

## Arguments

- B_bootstrap:

  An integer specifying the number of bootstrap replicates. Default is
  10000.

- bootstrap_type:

  A character string specifying the type of bootstrap. Must be one of
  `"REB0"`, `"REB1"`, `"REB2"`, `"PREB0"`, `"PREB1"`, `"PREB2"`, or
  `"MREB1"`. See
  [`bootstrap_downwind`](https://zy1225.github.io/RainAttr/reference/bootstrap_downwind.md)
  for their differences. Default is "PREB1".

- bootstrap_zero:

  Logical. If `TRUE`, the optional first-level bootstrap is performed to
  generate bootstrap samples of binary rainfall event indicators.
  Default is `TRUE`.

- discretize_rain:

  Logical. If `TRUE`, rainfall values are discretized in bootstrap
  resamples. Default is `TRUE`.

- winsorize_individual_rain:

  Logical. If `TRUE`, individual rainfall values in bootstrap samples
  that exceed the upper bound specified by `individual_rain_interval`
  are replaced with random draws from a uniform distribution over
  `[individual_rain_interval[1], individual_rain_interval[2]]`. Default
  is `TRUE`.

- individual_rain_interval:

  Numeric vector of length 2 specifying the lower and upper bounds for
  adjusting bootstrapped individual rainfall values that are too large
  when `winsorize_individual_rain = TRUE`. Default is `c(100,175)`.

- winsorize_total_rain:

  Logical. If `TRUE`, all individual rainfall values in each bootstrap
  sample are proportionally rescaled so that the total equals a random
  number drawn uniformly from
  `[total_rain_interval[1], total_rain_interval[2]]` whenever the total
  bootstrapped rainfall falls outside this interval. Default is `TRUE`.

- total_rain_interval:

  Numeric vector of length 2 specifying the lower and upper bounds for
  adjusting the total of bootstrapped rainfall values when
  `winsorize_total_rain = TRUE`. Default is `c(6000,60000)`.

- bootstrap_seed:

  An integer specifying the random seed for the bootstrap procedure.
  Reproducibility is guaranteed only if `bootstrap_parallel` is the
  same, since parallel execution changes the order of random number
  generation. Default is `NULL`, meaning no seed is set internally and
  users should call [`set.seed()`](https://rdrr.io/r/base/Random.html)
  beforehand to ensure reproducibility.

- bootstrap_parallel:

  Logical. If `TRUE`, each bootstrap run is executed in parallel across
  multiple workers. If `FALSE`, they are run sequentially. Default is
  `FALSE`.

- bootstrap_parallel_num_worker:

  An integer specifying the number of parallel workers to use when
  `bootstrap_parallel = TRUE`. By default, one fewer worker than the
  number of cores returned by
  [`parallel::detectCores()`](https://rdrr.io/r/parallel/detectCores.html)
  is used, with a minimum of one worker. If
  [`parallel::detectCores()`](https://rdrr.io/r/parallel/detectCores.html)
  returns `NA`, one worker is used.

- CI_level:

  A numeric value between 0 and 1 specifying the confidence level of the
  bootstrap percentile confidence intervals. Default is 0.95.

- store_bootstrap_rain:

  Logical. If `TRUE`, retain bootstrap samples for the log-transformed
  rainfall of all downwind (second-stage) observations in every
  bootstrap replicate. If `FALSE`, these samples are not retained to
  reduce memory usage. Default is `FALSE`.

## Value

A list containing all bootstrap options, suitable for passing to
[`rain_attr`](https://zy1225.github.io/RainAttr/reference/rain_attr.md).

## Details

This function is used to configure and store all settings needed for
performing two-level bootstrap analyses within
[`rain_attr`](https://zy1225.github.io/RainAttr/reference/rain_attr.md).

## See also

[`rain_attr`](https://zy1225.github.io/RainAttr/reference/rain_attr.md)
for the main function,
[`bootstrap_downwind`](https://zy1225.github.io/RainAttr/reference/bootstrap_downwind.md)
for more details on the two-level bootstrap procedure

## Examples

``` r
#Create default bootstrap options to account for highly unbalanced clustered data
# Specifically: bootstrap_type = 'PREB1' as proposed by Tho et al. (2025)
# A Proportional Random Effect Block Bootstrap for General Clustered Data.
# arXiv:2510.07770.
boot_options = bootstrap_opt()
str(boot_options)
#> List of 13
#>  $ B_bootstrap                  : num 10000
#>  $ bootstrap_type               : chr "PREB1"
#>  $ bootstrap_zero               : logi TRUE
#>  $ discretize_rain              : logi TRUE
#>  $ winsorize_individual_rain    : logi TRUE
#>  $ individual_rain_interval     : num [1:2] 100 175
#>  $ winsorize_total_rain         : logi TRUE
#>  $ total_rain_interval          : num [1:2] 6000 60000
#>  $ bootstrap_seed               : NULL
#>  $ bootstrap_parallel           : logi FALSE
#>  $ bootstrap_parallel_num_worker: num 3
#>  $ CI_level                     : num 0.95
#>  $ store_bootstrap_rain         : logi FALSE

#Bootstrap option with parallelization using one fewer worker than the
# number of detected cores, with a minimum of one worker.
# Use one worker if the number of cores cannot be detected.
# Set bootstrap_seed = 1 for reproducibility.
boot_options_parallel = bootstrap_opt(
  bootstrap_seed = 1,
  bootstrap_parallel = TRUE,
  bootstrap_parallel_num_worker = max(1L, parallel::detectCores() - 1L, na.rm = TRUE)
)
str(boot_options_parallel)
#> List of 13
#>  $ B_bootstrap                  : num 10000
#>  $ bootstrap_type               : chr "PREB1"
#>  $ bootstrap_zero               : logi TRUE
#>  $ discretize_rain              : logi TRUE
#>  $ winsorize_individual_rain    : logi TRUE
#>  $ individual_rain_interval     : num [1:2] 100 175
#>  $ winsorize_total_rain         : logi TRUE
#>  $ total_rain_interval          : num [1:2] 6000 60000
#>  $ bootstrap_seed               : num 1
#>  $ bootstrap_parallel           : logi TRUE
#>  $ bootstrap_parallel_num_worker: int 3
#>  $ CI_level                     : num 0.95
#>  $ store_bootstrap_rain         : logi FALSE
```
