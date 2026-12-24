test_that("IGcov_MLE fits IG-Gamma, IG-SBTN2, IG-SBTN3, IG-SBTN1 on ig_data_sample", {
  for (mix in c("gamma", "sbtn2", "sbtn3", "sbtn1")) {
    fit <- IGcov_MLE(Value ~ x_tvc + group + segment,
                     data = ig_data_sample, subject = "Id", mixing = mix)
    expect_s3_class(fit, "IGcov")
    expect_equal(fit$mixing, mix)
    expect_equal(fit$convergence, 0L)
    expect_length(fit$par, 7L)
    expect_true(all(is.finite(fit$par)))
    expect_true(all(is.finite(fit$par_stderr)))
    expect_true(fit$par[1] > 0)
    expect_true(fit$par[3] > 0)
    # Check signs of true regression effects (-0.8, -0.3, +0.3, -0.4)
    expect_lt(fit$par["x_tvc"], 0)
    expect_lt(fit$par["groupB"], 0)
    expect_gt(fit$par["segmentII"], 0)
    expect_lt(fit$par["segmentIII"], 0)
    expect_output(print(fit), "Inverse-Gaussian mixture model")
  }
})

test_that("Null model Value ~ 1 is nested in full model", {
  fit_null <- IGcov_MLE(Value ~ 1, data = ig_data_sample, subject = "Id", mixing = "gamma")
  fit_full <- IGcov_MLE(Value ~ x_tvc + group + segment,
                        data = ig_data_sample, subject = "Id", mixing = "gamma")
  expect_equal(fit_null$convergence, 0L)
  expect_length(fit_null$par, 3L)
  expect_gt(fit_null$value, fit_full$value)

  fit_null_s <- IGcov_MLE(Value ~ 1, data = ig_data_sample, subject = "Id", mixing = "sbtn2")
  fit_full_s <- IGcov_MLE(Value ~ x_tvc + group + segment,
                          data = ig_data_sample, subject = "Id", mixing = "sbtn2")
  expect_equal(fit_null_s$convergence, 0L)
  expect_gt(fit_null_s$value, fit_full_s$value)
})

test_that("Input validation catches malformed inputs cleanly", {
  expect_error(IGcov_MLE(Value ~ x_tvc, data = ig_data_sample, subject = "Missing"),
               "not found")
  expect_error(IGcov_MLE(Value ~ log(x_tvc), data = ig_data_sample, subject = "Id"),
               "plain variable names")
  expect_error(IGcov_MLE(Value ~ x_tvc, data = ig_data_sample, subject = "Id", level = 1.5),
               "strictly between 0 and 1")
  bad_df <- ig_data_sample
  bad_df$Value[1] <- -1
  expect_error(IGcov_MLE(Value ~ x_tvc, data = bad_df, subject = "Id"),
               "strictly positive")
})
