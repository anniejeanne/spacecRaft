test_that("OTD_multilevel returns expected output structure", {
  set.seed(1)

  out <- suppressWarnings(
    OTD_multilevel(
      Tnum = 3,
      Tmin = 0,
      Tmax = 1,
      modform = y ~ a + b * x,
      params = c(a = 0, b = 1),
      random_params = "b",
      cov_matrix = matrix(0.01, nrow = 1),
      n = 5,
      optimality = "c",
      target = "b",
      sigma = 0.1,
      mesh = 4,
      num_loops = 2,
      max_iter = 1,
      min_pct_conv = 0,
      fit_timeout = 4,
      graphing = FALSE,
      progress = FALSE
    )
  )

  expect_type(out, "list")
  expect_true(all(c("optimized_schedule", "final_criterion", "final_pct_conv",
                    "final_df", "df_history", "iterations_completed",
                    "settings") %in% names(out)))
  expect_length(out$optimized_schedule, 3)
})
