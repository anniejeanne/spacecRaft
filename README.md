
<!-- README.md is generated from README.Rmd. Please edit that file -->

# spacecRaft

<!-- badges: start -->
<!-- badges: end -->

`spacecRaft` provides tools for optimal temporal-design study planning.
It implements functions for identifying and comparing measurement
schedules in longitudinal research, including single-level and
multilevel designs.

The package is designed for researchers who want to evaluate how the
timing of repeated measurements affects statistical efficiency when
estimating parameters in linear or nonlinear change models.

## Installation

You can install the development version of `spacecRaft` from GitHub
with:

``` r
remotes::install_github("anniejeanne/spacecRaft")
```

## Main functions

`spacecRaft` currently includes four main functions:

- `OTD()` identifies an optimized temporal design for a single-level
  model.
- `OTD_multilevel()` identifies an optimized temporal design for a
  multilevel model.
- `compare_schedules()` compares fixed schedules for a single-level
  model.
- `compare_schedules_multilevel()` compares fixed schedules for a
  multilevel model.

## Example

This example compares a user-specified temporal design to an evenly
spaced reference design and an optional comparison design.

``` r
library(spacecRaft)

set.seed(1)

compare_schedules(
  schedule = c(0, 0.5, 1),
  comparison = c(0, 0.25, 1),
  modform = y ~ a + b * x,
  params = c(a = 0, b = 1),
  optimality = "c",
  target = "b",
  sigma = 0.1,
  reps = 10,
  min_pct_conv = 0,
  progress = FALSE
)
#>            type  schedules target_variance comparison_to_even_spacing
#> 1      schedule  0, 0.5, 1          2.0000                0.00% worse
#> 2 evenly-spaced  0, 0.5, 1          2.0000                       <NA>
#> 3    comparison 0, 0.25, 1          1.8462               7.69% better
#>   pct_convergence meets_min_pct_conv
#> 1             100               TRUE
#> 2             100               TRUE
#> 3             100               TRUE
```

## Optimization example

The `OTD()` function searches for an optimized measurement schedule over
a user-specified time window.

``` r
set.seed(1)

OTD(
  Tnum = 3,
  Tmin = 0,
  Tmax = 1,
  modform = y ~ a + b * x,
  params = c(a = 0, b = 1),
  optimality = "c",
  target = "b",
  sigma = 0.1,
  mesh = 4,
  num_loops = 100,
  max_iter = 2,
  min_pct_conv = 0.90,
  graphing = FALSE,
  progress = FALSE
)
```
