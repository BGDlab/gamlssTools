# Data-free prediction should reproduce, without the original fitting data, the
# same fitted parameters and centiles that predictAll(..., data = ) produces.
# Which models the rebuild accepts is tested in test-datafree-eligibility.R.

skip_if_not_installed("gamlss")

tol <- 1e-12

test_that("data-free parameters match predictAll for pb + factor + random", {
  f <- datafree_fixture(); d <- f$d; m <- f$m
  expect_true(.datafree_eligible_gamlss(m))

  nd   <- d[1:25, ]
  gold <- gamlss::predictAll(m, newdata = nd, data = d, type = "response")
  free <- .predictAll_nodata_gamlss(m, nd)

  for (p in m$parameters)
    expect_equal(free[[p]], gold[[p]], tolerance = tol, info = p)
})

test_that("purely parametric models are eligible and match predictAll", {
  d <- sim_datafree()
  m <- gamlss::gamlss(Pheno ~ Age + Sex, data = d, family = "NO", trace = FALSE)
  expect_true(.datafree_eligible_gamlss(m))

  nd   <- d[1:25, ]
  gold <- gamlss::predictAll(m, newdata = nd, data = d, type = "response")
  free <- .predictAll_nodata_gamlss(m, nd)
  expect_equal(free$mu,    gold$mu,    tolerance = tol)
  expect_equal(free$sigma, gold$sigma, tolerance = tol)
})

test_that("score_centiles centiles are data-free by default and match the gold path", {
  f <- datafree_fixture(); d <- f$d; m <- f$m

  free <- score_centiles(m, d)
  expect_equal(free, gold_centiles(m, d), tolerance = tol)
})

# fit_data alone no longer routes a rebuildable model through predictAll(), so
# the gamlss::predictAll() side of these comparisons asks for it explicitly
test_that("centile_fan_values default (data-free) matches gamlss::predictAll()", {
  f <- datafree_fixture(); d <- f$d; m <- f$m
  sim <- suppressMessages(sim_grid(d, "Age", "Sex", m))

  free   <- suppressMessages(centile_fan_values(m, sim, "Age"))
  legacy <- suppressMessages(centile_fan_values(m, sim, "Age", fit_data = d, datafree = FALSE))

  for (nm in names(free))
    expect_equal(unlist(free[[nm]]), unlist(legacy[[nm]]), tolerance = 1e-8, info = nm)
})

test_that("remove_effects default (data-free) matches gamlss::predictAll()", {
  f <- datafree_fixture(); d <- f$d; m <- f$m

  free   <- suppressMessages(remove_effects(m, d, rm_terms = "Sex"))
  legacy <- suppressMessages(remove_effects(m, d, fit_data = d, rm_terms = "Sex",
                                            datafree = FALSE))
  expect_equal(free$Pheno, legacy$Pheno, tolerance = tol)
})

test_that("aliased (NA) coefficients don't poison the data-free prediction", {
  d <- sim_datafree()
  # pb(Age) already carries a linear Age, so the extra Age main effect is
  # aliased and gamlss stores NA for it
  m <- gamlss::gamlss(Pheno ~ pb(Age) + Sex + Age * Sex + random(Study),
                      sigma.formula = ~ pb(Age),
                      data = d, family = "BCCG", trace = FALSE)
  expect_true(anyNA(coef(m, "mu")[attr(terms(m$mu.formula), "term.labels") != "random(Study)"]))

  nd   <- d[1:25, ]
  gold <- gamlss::predictAll(m, newdata = nd, data = d, type = "response")
  free <- .predictAll_nodata_gamlss(m, nd)

  for (p in m$parameters) {
    expect_false(anyNA(free[[p]]), info = p)
    expect_equal(free[[p]], gold[[p]], tolerance = tol, info = p)
  }

  expect_equal(score_centiles(m, d), gold_centiles(m, d), tolerance = tol)
})

test_that("a newdata missing a pb() or random() covariate is an error, not a 0-length prediction", {
  f <- datafree_fixture(); d <- f$d; m <- f$m
  nd <- d[1:5, ]
  expect_error(.predict_params_gamlss(m, transform(nd, Age = NULL)),
               "missing column\\(s\\) needed to predict mu: Age")
  expect_error(quiet(.predict_params_gamlss(m, transform(nd, Study = NULL))),
               "missing column\\(s\\) needed to predict mu: Study")
  expect_error(.predict_params_gamlss(sanitize_gamlss(m), transform(nd, Age = NULL)),
               "missing column")
})
