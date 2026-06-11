test_that("compare_schedules returns expected output structure", {
  set.seed(1)

  out <- compare_schedules(
    schedule = c(0, 0.5, 1),
    comparison = c(0, 0.25, 1),
    modform = y ~ a + b * x,
    params = c(a = 0, b = 1),
    optimality = "c",
    target = "b",
    sigma = 0.1,
    reps = 5,
    min_pct_conv = 0,
    progress = FALSE
  )

  expect_s3_class(out, "data.frame")
  expect_true(all(c("type", "schedules", "target_variance",
                    "comparison_to_even_spacing",
                    "pct_convergence", "meets_min_pct_conv") %in% names(out)))
  expect_equal(nrow(out), 3)
})
