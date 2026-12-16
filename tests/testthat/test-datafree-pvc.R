# pvc() smooths are rebuilt from their B-spline coefficients. predict() can't be
# used as the gold standard for pvc(by = <numeric>) -- it re-centres the by
# variable on the mean of data + newdata -- so the reference here is the fit's
# own link-scale predictor, X %*% coef + rowSums(s), which is exactly what the
# rebuilt terms must reproduce on the training rows.

skip_if_not_installed("gamlss")

expect_matches_fit <- function(m, data = NULL, d) {
  m2 <- .pvc_fill_by_means(m, data)
  for (p in m$parameters)
    expect_equal(.lp_nodata_gamlss(m2, p, d), fit_lp(m, p), tolerance = 1e-12, info = p)
}

test_that("pvc(by = numeric) is rebuilt exactly when z is also a linear term", {
  d <- sim_pvc()
  m <- fit_pvc(y ~ z + pvc(x, by = z), ~ pvc(x), d)
  expect_true(.datafree_eligible_gamlss(m))
  expect_matches_fit(m, d = d)
})

test_that("pvc(by = numeric) predictions don't depend on the rest of newdata", {
  d <- sim_pvc()
  m <- fit_pvc(y ~ z + pvc(x, by = z), d = d)
  nd  <- d[1:3, ]
  nd2 <- transform(nd, z = c(50, nd$z[2:3]))
  a <- .predictAll_nodata_gamlss(m, nd)
  b <- .predictAll_nodata_gamlss(m, nd2)
  expect_equal(a$mu[2:3], b$mu[2:3])
  # and a row predicted alone equals the same row predicted in a batch
  expect_equal(.predictAll_nodata_gamlss(m, nd[2, ])$mu, a$mu[2])
})

test_that("without a linear z term the by-mean must come from the data", {
  d <- sim_pvc()
  m <- fit_pvc(y ~ pvc(x, by = z), d = d)
  expect_false(.datafree_eligible_gamlss(m))
  expect_error(.predict_params_gamlss(m, d[1:5, ]), "training mean")

  # with fit_data: exact rebuilt path, not the mis-centred predictAll()
  expect_matches_fit(m, data = d, d = d)
  nd <- d[1:3, ]
  p_full <- .predict_params_gamlss(m, nd, data = d)$mu
  p_one  <- .predict_params_gamlss(m, nd[2, ], data = d)$mu
  expect_equal(p_one, p_full[2])
})

test_that("pvc(by = factor) is rebuilt exactly, including method = 'ML' (no stored coef)", {
  d <- sim_pvc()
  for (meth in c("ML", "GAIC")) {
    m <- fit_pvc(y ~ g + pvc(x, by = g, method = meth), d = d)
    expect_true(.datafree_eligible_gamlss(m), info = meth)
    expect_matches_fit(m, d = d)
  }
})

test_that("pvc(by = numeric) is rebuilt exactly for every lambda method", {
  # each method stores its own coef: the rebuild must reproduce the fit's
  # predictor for all of them, with z as a linear term (mean read from the
  # model) and without (mean from the data), in mu and in sigma.
  # sim_pvc_skewed(): with sim_pvc()'s symmetric z, GAIC's lambda sits at its
  # 1e7 cap (a near-linear curve), so the smooth would barely be tested
  d <- sim_pvc_skewed()
  # each smoother's lambda is well inside gamlss's [1e-7, 1e7] limits, i.e. a
  # genuinely curved smooth was selected
  expect_lambda_interior <- function(m, ps, meth) {
    for (p in ps) {
      lam <- m[[paste0(p, ".coefSmo")]][[1]]$lambda
      expect_true(lam > 1 && lam < 1e5,
                  info = sprintf("%s %s lambda = %g; re-pick sim_pvc_skewed()'s seed",
                                 meth, p, lam))
    }
  }
  for (meth in c("ML", "GAIC", "GCV")) {
    pv <- sprintf("pvc(x, by = z, method = '%s')", meth)
    m <- fit_pvc(as.formula(paste("y ~ z +", pv)),
                 as.formula(paste("~ z +", pv)), d)
    expect_true(m$converged, info = meth)
    expect_equal(c(m$mu.coefSmo[[1]]$method, m$sigma.coefSmo[[1]]$method),
                 c(meth, meth))
    expect_lambda_interior(m, c("mu", "sigma"), meth)
    expect_true(.datafree_eligible_gamlss(m), info = meth)
    expect_matches_fit(m, d = d)

    m <- fit_pvc(as.formula(paste("y ~", pv)), d = d)
    expect_true(m$converged, info = meth)
    expect_lambda_interior(m, "mu", meth)
    expect_false(.datafree_eligible_gamlss(m), info = meth)
    expect_matches_fit(m, data = d, d = d)
  }
})

test_that("pvc() without by, and with non-default control, is rebuilt exactly", {
  d <- sim_pvc()
  m <- fit_pvc(y ~ pvc(x, control = pvc.control(degree = 2, inter = 15)),
               ~ pvc(x, inter = 8), d)
  expect_true(.datafree_eligible_gamlss(m))
  expect_matches_fit(m, d = d)
})

test_that("pvc() on a transformed covariate or with quantile knots is not eligible", {
  d <- sim_pvc()
  expect_false(.datafree_eligible_gamlss(fit_pvc(y ~ pvc(log(x)), d = d)))
  # quantile knots make the fit itself slow, so use a small sample for that one
  expect_false(.datafree_eligible_gamlss(
    fit_pvc(y ~ pvc(x, control = pvc.control(quantiles = TRUE)), d = sim_pvc(n = 60))))
})

test_that("drop.term on a pvc() by variable removes that term", {
  d <- sim_pvc()
  m <- fit_pvc(y ~ z + pvc(x, by = z), d = d)
  lp_full <- .lp_nodata_gamlss(m, "mu", d)
  lp_drop <- .lp_nodata_gamlss(m, "mu", d, drop.term = "z")
  pvc_col <- m$mu.s[, 1]
  # dropping z removes every term involving it: the pvc term and the parametric
  # z term (as a pb(z) would be dropped whole)
  expect_equal(lp_full - lp_drop, unname(pvc_col + coef(m, "mu")[["z"]] * d$z),
               tolerance = 1e-12)
})

# sanitize_gamlss() on pvc() models is tested in test-sanitize.R
# routing a pvc() model when fit_data is supplied is tested in test-datafree-arg.R

# ---- review regressions ------------------------------------------------------

test_that("a newdata missing a pvc() covariate is an error, not a 0-length prediction", {
  d <- sim_pvc()
  m <- fit_pvc(y ~ pvc(x, by = z), ~ pvc(x), d)
  clean <- sanitize_gamlss(m, fit_data = d)
  for (mod in list(m, clean)) {
    fd <- if (identical(mod, m)) d                     # unsanitized needs the by-mean
    # the by variable, then the smoothing covariate
    expect_error(.predict_params_gamlss(mod, data.frame(x = 1:3), data = fd),
                 "missing column\\(s\\) needed to predict mu: z")
    expect_error(.predict_params_gamlss(mod, data.frame(z = 1:3), data = fd),
                 "missing column\\(s\\) needed to predict mu: x")
  }
  # downstream: no all-NA fan any more
  expect_error(suppressMessages(capture.output(
    centile_fan_values(clean, list(all = data.frame(x = 1:5)), "x"))),
    "missing column")
})

test_that("fit_data that isn't the fitting data is an error; reordered rows are fine", {
  d <- sim_pvc()
  m <- fit_pvc(y ~ pvc(x, by = z), d = d)
  nd <- data.frame(x = c(2, 5, 8), z = c(2, 5, 8))
  right <- .predict_params_gamlss(m, nd, data = d)$mu

  # a different cohort, and the right rows with a shifted by variable
  expect_error(.predict_params_gamlss(m, nd, data = d[d$z > 6, ]), "fitted on 400")
  bad <- d; bad$z[1:10] <- bad$z[1:10] + 1
  expect_error(.predict_params_gamlss(m, nd, data = bad), "is not the `z`")
  expect_error(sanitize_gamlss(m, fit_data = bad), "is not the `z`")

  # the same rows in another order: no warning, same answer
  shuf <- d[sample(nrow(d)), ]
  expect_no_warning(p <- .predict_params_gamlss(m, nd, data = shuf)$mu)
  expect_equal(p, right, tolerance = 1e-12)
})

test_that("GAIC pvc(x, by = z) matches predictAll() on mu when newdata's z mean = training mean", {
  # predictAll() re-centres z on the mean of data + newdata. With newdata's z
  # averaging exactly the training mean that combined mean is unchanged, and with
  # x inside the training range (and n well above 99) so is the basis, so the two
  # paths agree up to predictAll()'s refit drift: it re-fits the smoother and
  # re-tunes lambda on the final working response, which reproduces fitted(m)
  # only to gamlss's convergence tolerance (~1e-5 here), while the rebuild
  # reproduces it to ~1e-14 (see expect_matches_fit()).
  d <- sim_pvc()
  m <- suppressWarnings(gamlss::gamlss(y ~ z + pvc(x, by = z, method = "GAIC"),
                                       data = d, family = GA, trace = FALSE))
  expect_true(.datafree_eligible_gamlss(m))
  zbar <- mean(d$z)
  # z varies around zbar, offsets summing to 0 so the mean is exactly zbar
  nd <- data.frame(x = seq(min(d$x) + 0.05, max(d$x) - 0.05, length.out = 40),
                   z = zbar + rep(c(-3, -1, 1, 3), 10))
  expect_equal(mean(nd$z), zbar)

  # the pvc() term is far from 0 on these rows, so this tests the smooth itself
  cf  <- coef(m, "mu")
  lin <- cf[["(Intercept)"]] + cf[["z"]] * nd$z
  expect_gt(max(abs(.lp_nodata_gamlss(m, "mu", nd) - lin)), 0.1)

  free <- .predict_params_gamlss(m, nd)$mu
  gold <- gamlss::predictAll(m, newdata = nd, data = d, type = "response")$mu
  expect_equal(free, gold, tolerance = 1e-3)

  # control: shift newdata's z mean by 0.5 and predictAll() mis-centres, by far
  # more than the tolerance above
  nd2  <- transform(nd, z = z + 0.5)
  gold2 <- gamlss::predictAll(m, newdata = nd2, data = d, type = "response")$mu
  expect_gt(max(abs(.predict_params_gamlss(m, nd2)$mu - gold2) / gold2), 1e-2)

  # at z = zbar only the parametric part remains (the smooth is centred there)
  nd0 <- transform(nd, z = zbar)
  expect_equal(.lp_nodata_gamlss(m, "mu", nd0),
               rep(cf[["(Intercept)"]] + cf[["z"]] * zbar, nrow(nd0)),
               tolerance = 1e-12)
})
