test_that("IGcov_expected_value and IGcov_log_pred_density match direct integration", {
  for (mix in c("gamma", "sbtn2", "sbtn3", "sbtn1")) {
    fit <- IGcov_MLE(Value ~ x_tvc + group + segment,
                     data = ig_data_sample, subject = "Id", mixing = mix)

    # Pick 2 observed subjects + 1 brand-new subject
    ids <- unique(ig_data_sample$Id)[1:2]
    last_r <- ig_data_sample[!duplicated(ig_data_sample$Id, fromLast = TRUE), ]
    nd <- last_r[match(ids, last_r$Id), c("Id", "Value", "x_tvc", "group", "segment")]
    nd_new <- nd[1, , drop = FALSE]
    nd_new$Id <- 999999L
    nd_all <- rbind(nd, nd_new)
    nd_all$x_tvc <- 0.15

    es  <- IGcov_expected_value(fit, newdata = nd_all, history = ig_data_sample)
    lpd <- IGcov_log_pred_density(fit, newdata = nd_all, history = ig_data_sample)

    expect_equal(nrow(es), 3L)
    expect_equal(es$n_obs[3], 0)
    expect_true(all(is.finite(es$expected_value) & es$expected_value > 0))
    expect_true(all(is.finite(lpd)))

    # Verify predictive density integrates to 1 and its mean equals expected_value
    for (r in c(1L, 3L)) {
      f_z <- function(zv) vapply(zv, function(z) {
        row_r <- nd_all[r, , drop = FALSE]; row_r$Value <- z
        exp(IGcov_log_pred_density(fit, newdata = row_r, history = ig_data_sample))
      }, numeric(1))
      area <- integrate(function(u) f_z(exp(u)) * exp(u), -15, 30, rel.tol = 1e-8)$value
      mean_z <- integrate(function(u) exp(2 * u) * f_z(exp(u)), -15, 30, rel.tol = 1e-8)$value
      expect_equal(area, 1, tolerance = 1e-6)
      expect_equal(es$expected_value[r], mean_z, tolerance = 1e-5)
    }
  }
})
