test_that("compare_schedules_multilevel returns expected output structure", {
  set.seed(1)

  out <- compare_schedules_multilevel(
    schedule = c(0, 0.5, 1),
    comparison = c(0, 0.25, 1),
    modform = y ~ a + b * x,
    params = c(a = 0, b = 1),
    random_params = "b",
    cov_matrix = matrix(0.01, nrow = 1),
    n = 5,
    optimality = "c",
    target = "b",
    sigma = 0.1,
    reps = 2,
    min_pct_conv = 0,
    fit_timeout = 4,
    progress = FALSE
  )

  expect_s3_class(out, "data.frame")
  expect_true(all(c("type", "schedules", "target_variance",
                    "comparison_to_even_spacing",
                    "pct_convergence", "meets_min_pct_conv") %in% names(out)))
  expect_equal(nrow(out), 3)
})
