# An unconverged gamlss fit stores smoother coefficients that needn't match its
# fitted values, so the data-free rebuild refuses it. The bootstrap CI functions
# drop unconverged replicates instead of failing on one bad model.

skip_if_not_installed("gamlss")

warns_of <- function(expr) {
  w <- character()
  withCallingHandlers(expr,
    warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") },
    message = function(c) invokeRestart("muffleMessage"))
  w
}

test_that("the rebuild refuses a model that did not converge", {
  f <- datafree_fixture(); d <- f$d; m <- f$m
  expect_true(m$converged)
  m1 <- suppressWarnings(gamlss::gamlss(
    Pheno ~ pb(Age) + Sex + random(Study), sigma.formula = ~ pb(Age),
    data = d, family = "BCCG", trace = FALSE, control = gamlss::gamlss.control(n.cyc = 1, trace = FALSE)))
  expect_false(m1$converged)

  nd <- d[1:5, ]
  expect_error(quiet(.predict_params_gamlss(m1, nd)), "did not converge")
  expect_error(quiet(score_centiles(m1, nd)), "did not converge")
  expect_error(quiet(centile_fan_values(m1, list(all = nd), "Age", centiles = 0.5)),
               "did not converge")
  # supplying the data doesn't route around it: a rebuildable model is rebuilt
  expect_error(quiet(.predict_params_gamlss(m1, nd, data = d)), "did not converge")
  # a converged model is unaffected
  expect_no_error(quiet(.predict_params_gamlss(m, nd)))
  # sanitize_gamlss() refuses it too, so a sanitized model is always converged
  expect_error(sanitize_gamlss(m1), "converged")

  # predictAll() on request is the user's call, and isn't checked
  expect_no_error(quiet(suppressWarnings(
    .predict_params_gamlss(m1, nd, data = d, datafree = FALSE))))
})

test_that("bootstrap functions skip unconverged replicates and run on the rest", {
  f <- datafree_fixture(); d <- f$d; m <- f$m
  grid <- suppressMessages(sim_grid(d, "Age", "Sex", m))
  set.seed(3)
  quiet(bl <- suppressWarnings(bootstrap_gamlss(m, df = d, B = 2, type = "resample")))
  expect_true(all(vapply(bl, `[[`, logical(1), "converged")))
  bad <- bl[[1]]; bad$converged <- FALSE
  mixed <- c(bl, list(bad))
  skip_msg <- "skipping 1 of 3 bootstrap model(s) that did not converge"

  for (df_flag in c(TRUE, FALSE)) {
    info <- paste("datafree =", df_flag)
    # same CI as if the bad replicate had never been there
    w <- warns_of(ci_mixed <- gamlss_ci(mixed, "Age", "Sex", sim_data_list = grid,
                                        datafree = df_flag))
    expect_equal(sum(grepl(skip_msg, w, fixed = TRUE)), 1, info = info)
    quiet(suppressWarnings(ci_ok <- gamlss_ci(bl, "Age", "Sex", sim_data_list = grid,
                                              datafree = df_flag)))
    expect_equal(ci_mixed, ci_ok, info = info)

    w <- warns_of(pk_mixed <- peak_ci(mixed, "Age", "Sex", sim_data_list = grid,
                                      datafree = df_flag))
    expect_equal(sum(grepl(skip_msg, w, fixed = TRUE)), 1, info = info)
    quiet(suppressWarnings(pk_ok <- peak_ci(bl, "Age", "Sex", sim_data_list = grid,
                                            datafree = df_flag)))
    expect_equal(pk_mixed, pk_ok, info = info)

    w <- warns_of(get_median_diffs(m, d, "Age", "Sex", boot_list = mixed,
                                   sim_data_list = grid, datafree = df_flag))
    expect_equal(sum(grepl(skip_msg, w, fixed = TRUE)), 1, info = info)

    # the plotting wrapper gets it through gamlss_ci(), once
    w <- warns_of(plot_centile_cis(m, d, "Age", "Sex", boot_list = mixed,
                                   sim_data_list = grid, datafree = df_flag))
    expect_equal(sum(grepl(skip_msg, w, fixed = TRUE)), 1, info = info)
  }

  # no converged replicate at all is an error
  all_bad <- lapply(bl, function(b) { b$converged <- FALSE; b })
  expect_error(quiet(gamlss_ci(all_bad, "Age", "Sex", sim_data_list = grid)),
               "none of the 2 bootstrap models converged")
})
