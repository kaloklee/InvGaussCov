test_that("Diagnostic plotting functions run cleanly for IG-Gamma and IG-SBTN2", {
  tf <- tempfile(fileext = ".pdf")
  grDevices::pdf(tf)
  on.exit({ grDevices::dev.off(); unlink(tf) }, add = TRUE)

  for (mix in c("gamma", "sbtn2")) {
    fit <- IGcov_MLE(Value ~ x_tvc + group + segment,
                     data = ig_data_sample, subject = "Id", mixing = mix)

    pm_m <- IGcov_plot_mixing(fit, scale = "mean", n = 80)
    pm_p <- IGcov_plot_mixing(fit, scale = "psi",  n = 80)
    expect_true(all(is.finite(pm_m$density)))
    expect_true(all(is.finite(pm_p$density)))

    po_lin <- IGcov_plot_obs(fit, ig_data_sample, log_scale = FALSE, n = 60)
    po_log <- IGcov_plot_obs(fit, ig_data_sample, log_scale = TRUE,  n = 60)
    expect_true(all(is.finite(po_lin$fitted)))
    expect_true(all(is.finite(po_log$fitted)))

    pa <- IGcov_plot_avg(fit, ig_data_sample, n = 60)
    expect_true(all(is.finite(pa$fitted)))
    expect_gt(pa$n_time_varying, 0L)
  }
})
