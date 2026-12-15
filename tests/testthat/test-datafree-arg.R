# `datafree = FALSE` forces every prediction through gamlss::predictAll() on the
# fitting data -- the field-standard path -- instead of rebuilding the model from
# its coefficients. It is refused for models with a numeric-by pvc() term
# (predictAll() re-centres the by variable on data + newdata), for sanitized
# models, and without the fitting data.

skip_if_not_installed("gamlss")

# predictAll() on the fixture, the reference every forced path must hit
gold_params <- function(m, newdata, d) {
  quiet(p <- gamlss::predictAll(m, newdata = newdata, data = d, type = "response"))
  p
}

# Record what reaches the dispatcher (the flag, and which data came with it)
# while still running it, for the wrappers whose output can't be compared
# directly. Bound to the calling test.
record_dispatch <- function(env = parent.frame()) {
  rec  <- new.env()
  rec$log <- list()
  orig <- .predict_params_gamlss
  testthat::local_mocked_bindings(
    .predict_params_gamlss = function(object, newdata, data = NULL, drop.term = NULL,
                                      datafree = TRUE) {
      rec$log[[length(rec$log) + 1]] <- list(
        datafree = datafree, has_data = !is.null(data),
        own_sample = is.data.frame(object$call$data) && identical(data, object$call$data))
      orig(object, newdata, data = data, drop.term = drop.term, datafree = datafree)
    },
    .package = "gamlssTools", .env = env)
  rec
}
flags <- function(rec) vapply(rec$log, `[[`, logical(1), "datafree")

# ---- the dispatcher ----------------------------------------------------------

test_that("datafree = FALSE returns exactly what gamlss::predictAll() returns", {
  f <- datafree_fixture(); d <- f$d; m <- f$m
  nd <- d[1:40, ]
  quiet(forced <- .predict_params_gamlss(m, nd, data = d, datafree = FALSE))
  gold <- gold_params(m, nd, d)
  for (p in m$parameters) expect_identical(forced[[p]], gold[[p]], info = p)

  # not vacuous: the rebuild differs (predictAll() refits the pb() smooths)
  rebuilt <- .predict_params_gamlss(m, nd, data = d)
  expect_gt(max(abs(rebuilt$mu - forced$mu)), 0)
})

test_that("datafree = FALSE is refused without data, for sanitized and numeric-by pvc() models", {
  f <- datafree_fixture(); d <- f$d; m <- f$m
  nd <- d[1:5, ]
  expect_error(.predict_params_gamlss(m, nd, datafree = FALSE), "needs the data")
  expect_error(.predict_params_gamlss(sanitize_gamlss(m), nd, data = d, datafree = FALSE),
               "sanitized model")
  expect_error(.predict_params_gamlss(m, nd, data = d, datafree = NA), "TRUE or FALSE")

  set.seed(9)
  d$Z <- rnorm(nrow(d), 3, 1)
  nd <- d[1:5, ]
  mn <- suppressWarnings(gamlss::gamlss(Pheno ~ Z + pvc(Age, by = Z), data = d,
                                        family = "NO", trace = FALSE))
  expect_error(.predict_params_gamlss(mn, nd, data = d, datafree = FALSE),
               "numeric z.*mu: pvc\\(Age, by = Z\\)")
  # ... when the numeric-by term is only in sigma, and through a user-facing function
  ms <- suppressWarnings(gamlss::gamlss(Pheno ~ Z + pb(Age), sigma.formula = ~ pvc(Age, by = Z),
                                        data = d, family = "NO", trace = FALSE))
  expect_error(.predict_params_gamlss(ms, nd, data = d, datafree = FALSE),
               "sigma: pvc\\(Age, by = Z\\)")
  expect_error(score_centiles(ms, nd, fit_data = d, datafree = FALSE), "numeric z")
})

test_that("datafree = FALSE sends factor-by and no-by pvc() models to predictAll()", {
  d <- sim_datafree(); nd <- d[1:40, ]
  others <- list(
    factor_by = list(Pheno ~ Sex + pvc(Age, by = Sex), ~ 1),
    no_by     = list(Pheno ~ pvc(Age), ~ 1),
    sigma     = list(Pheno ~ pb(Age), ~ pvc(Age, by = Sex)))
  for (nm in names(others)) {
    mp <- suppressWarnings(gamlss::gamlss(others[[nm]][[1]], sigma.formula = others[[nm]][[2]],
                                          data = d, family = "NO", trace = FALSE))
    expect_length(.numeric_pvc_labels(mp), 0)
    forced <- suppressWarnings(.predict_params_gamlss(mp, nd, data = d, datafree = FALSE))
    gold   <- suppressWarnings(gamlss::predictAll(mp, newdata = nd, data = d, type = "response"))
    for (p in mp$parameters) expect_identical(forced[[p]], gold[[p]], info = paste(nm, p))
  }
})

# the converse: with datafree left TRUE, supplying the data must NOT send a
# rebuildable model to predictAll()
test_that("supplying fit_data doesn't route a rebuildable model through predictAll()", {
  # predictAll() refits a GAIC pvc() in sigma and misses even the training rows
  # (gamlss 5.5.0); the rebuild reproduces the fit
  d <- sim_pvc()
  m <- fit_pvc(y ~ z + pb(x), ~ pvc(x, method = "GAIC"), d)
  expect_true(m$converged)
  with_data <- .predict_params_gamlss(m, d, data = d)
  expect_identical(with_data, .predict_params_gamlss(m, d))
  expect_equal(with_data$sigma, unname(fitted(m, "sigma")), tolerance = 1e-10)
})

# ---- user-facing functions: values -------------------------------------------

test_that("score_centiles() and centile_coverage() score with predictAll() when asked", {
  f <- datafree_fixture(); d <- f$d; m <- f$m
  quiet(g <- gold_centiles(m, d))
  quiet(forced <- score_centiles(m, d, fit_data = d, datafree = FALSE))
  expect_equal(forced, g, tolerance = 1e-12)

  # with datafree = FALSE, centile_coverage() treats `data` as the fitting data
  quiet(cov_forced <- centile_coverage(m, d, plot = FALSE, group = "Sex",
                                       datafree = FALSE))
  cov_gold <- centile_coverage(data = d, centiles = g, plot = FALSE, group = "Sex")
  expect_equal(cov_forced, cov_gold)
  # the argument belongs to scoring, not to pre-scored centiles
  expect_error(centile_coverage(data = d, centiles = g, plot = FALSE, datafree = FALSE),
               "only applies when scoring")
  # the default path works too (the ifelse(..., NULL, ...) bug broke it)
  quiet(cov_free <- centile_coverage(m, d, plot = FALSE, group = "Sex"))
  expect_s3_class(cov_free, "data.frame")
})

test_that("centile_fan_values(), sigma_values() and remove_effects() use predictAll() when asked", {
  f <- datafree_fixture(); d <- f$d; m <- f$m
  grid <- suppressMessages(sim_grid(d, "Age", "Sex", m))

  quiet(cent <- centile_fan_values(m, grid, "Age", centiles = 0.5, fit_data = d,
                                   datafree = FALSE))
  quiet(sig  <- sigma_values(m, grid, "Age", fit_data = d, datafree = FALSE))
  for (lv in names(grid)) {
    g <- gold_params(m, grid[[lv]], d)
    expect_equal(cent[[paste0("fanCentiles_", lv)]]$cent_0.5,
                 qBCCG(0.5, mu = g$mu, sigma = g$sigma, nu = g$nu), tolerance = 1e-12, info = lv)
    expect_equal(sig[[paste0("sigma_", lv)]]$sigma, g$sigma, tolerance = 1e-12, info = lv)
  }

  quiet(res <- remove_effects(m, d, fit_data = d, rm_terms = "Sex", datafree = FALSE))
  held <- d; held$Sex <- factor(rep(stat_mode(d$Sex), nrow(d)), levels = levels(d$Sex))
  expected <- d$Pheno - (gold_params(m, d, d)$mu - gold_params(m, held, d)$mu)
  expect_equal(res$Pheno, expected, tolerance = 1e-12)
})

# ---- user-facing functions: plumbing -----------------------------------------

test_that("plotting and trajectory wrappers pass datafree = FALSE all the way down", {
  f <- datafree_fixture(); d <- f$d; m <- f$m
  grid <- suppressMessages(sim_grid(d, "Age", "Sex", m))
  runs <- list(
    make_centile_fan  = function() make_centile_fan(m, d, "Age", "Sex", sim_grid_list = grid,
                                                    remove_point_effect = "Study",
                                                    datafree = FALSE),
    centile_fan_minimal = function() centile_fan_minimal(m, d, "Age", "Sex",
                                                         sim_grid_list = grid, datafree = FALSE),
    compare_centile_fans = function() compare_centile_fans(m, m, d, "Age", facet_var = "Sex",
                                                           sim_grid_list = grid, datafree = FALSE),
    plot_sigma        = function() plot_sigma(m, d, "Age", "Sex", sim_data_list = grid,
                                              datafree = FALSE),
    trajectory_diff   = function() trajectory_diff(m, d, "Age", "Sex", sim_data_list = grid,
                                                   datafree = FALSE),
    pheno_at_centiles = function() pheno_at_centiles(m, d, "Age", "Sex", centiles = 0.5,
                                                     sim_grid_list = grid, datafree = FALSE))
  for (nm in names(runs)) {
    rec <- record_dispatch()
    quiet(suppressWarnings(runs[[nm]]()))
    expect_gt(length(rec$log), 0)
    expect_true(all(!flags(rec)), info = nm)
    expect_true(all(vapply(rec$log, `[[`, logical(1), "has_data")), info = nm)
  }
})

test_that("bootstrap CI functions predict each bootstrap model on its own sample", {
  f <- datafree_fixture(); d <- f$d; m <- f$m
  grid <- suppressMessages(sim_grid(d, "Age", "Sex", m))
  set.seed(3)
  quiet(bl <- suppressWarnings(bootstrap_gamlss(m, df = d, B = 2, type = "resample")))

  runs <- list(
    gamlss_ci        = function() gamlss_ci(bl, "Age", "Sex", sim_data_list = grid,
                                            datafree = FALSE),
    gamlss_ci_sigma  = function() gamlss_ci(bl, "Age", "Sex", sim_data_list = grid,
                                            moment = "sigma", datafree = FALSE),
    peak_ci          = function() peak_ci(bl, "Age", "Sex", sim_data_list = grid,
                                          datafree = FALSE),
    plot_centile_cis = function() plot_centile_cis(m, d, "Age", "Sex", boot_list = bl,
                                                   sim_data_list = grid, datafree = FALSE),
    plot_sigma_cis   = function() plot_sigma_cis(m, d, "Age", "Sex", boot_list = bl,
                                                 sim_data_list = grid, datafree = FALSE))
  for (nm in names(runs)) {
    rec <- record_dispatch()
    quiet(suppressWarnings(runs[[nm]]()))
    expect_true(all(!flags(rec)), info = nm)
    # every bootstrap-model call got that model's own bootstrap sample
    own <- vapply(rec$log, `[[`, logical(1), "own_sample")
    expect_equal(sum(own), length(bl) * length(grid), info = nm)
  }

  # get_median_diffs: bootstrap models on their own samples, the original on df
  rec <- record_dispatch()
  quiet(res <- suppressWarnings(get_median_diffs(m, d, "Age", "Sex", boot_list = bl,
                                                 sim_data_list = grid, datafree = FALSE)))
  expect_true(all(!flags(rec)))
  expect_true(all(vapply(rec$log, `[[`, logical(1), "has_data")))
  expect_equal(sum(vapply(rec$log, `[[`, logical(1), "own_sample")), length(bl) * length(grid))
  expect_false(anyNA(res))

  # the forced values are predictAll()'s, on the bootstrap model's own sample
  quiet(one <- centile_fan_values(bl[[1]], grid, "Age", centiles = 0.5,
                                  fit_data = bl[[1]]$call$data, datafree = FALSE))
  g <- gold_params(bl[[1]], grid[[1]], bl[[1]]$call$data)
  expect_equal(one[[1]]$cent_0.5, qBCCG(0.5, g$mu, g$sigma, g$nu), tolerance = 1e-12)
})

test_that("datafree = FALSE through a wrapper is refused for a numeric-by pvc() model", {
  d <- sim_datafree()
  set.seed(9)
  d$Z <- rnorm(nrow(d), 3, 1)
  mp <- suppressWarnings(gamlss::gamlss(Pheno ~ Sex + Z + pvc(Age, by = Z), data = d,
                                        family = "NO", trace = FALSE))
  expect_error(quiet(make_centile_fan(mp, d, "Age", "Sex", datafree = FALSE)),
               "numeric z")
  # the default still works
  quiet(p <- make_centile_fan(mp, d, "Age", "Sex", show_points = FALSE))
  expect_s3_class(p, "ggplot")
})

# ---- extrapolation warning on the predictAll() path ---------------------------

test_that("the predictAll() path warns, via check_range(), when newdata leaves the fitting range", {
  f <- datafree_fixture(); d <- f$d; m <- f$m
  grid <- suppressMessages(sim_grid(d, "Age", "Sex", m))
  far  <- lapply(grid, function(g) { g$Age <- g$Age + 30; g })
  warns_of <- function(expr) {
    w <- character()
    withCallingHandlers(expr,
      warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") },
      message = function(c) invokeRestart("muffleMessage"))
    w
  }
  range_warn <- "outside the numeric range: Age ("

  # in range: silent
  w <- warns_of(centile_fan_values(m, grid, "Age", centiles = 0.5, fit_data = d, datafree = FALSE))
  expect_false(any(grepl(range_warn, w, fixed = TRUE)))

  # out of range: forced predictAll(), through each kind of caller
  expect_true(any(grepl(range_warn, warns_of(
    centile_fan_values(m, far, "Age", centiles = 0.5, fit_data = d, datafree = FALSE)), fixed = TRUE)))
  expect_true(any(grepl(range_warn, warns_of(
    sigma_values(m, far, "Age", fit_data = d, datafree = FALSE)), fixed = TRUE)))
  out <- d[1:3, ]; out$Age <- c(25, 40, 60)
  expect_true(any(grepl(range_warn, warns_of(
    remove_effects(m, rbind(d, out), rm_terms = "Sex", fit_data = d, datafree = FALSE)), fixed = TRUE)))

  # ... and when a model that can't be rebuilt falls back to predictAll()
  m_cs <- gamlss::gamlss(Pheno ~ cs(Age) + Sex, sigma.formula = ~ Age,
                         data = d, family = "BCCG", trace = FALSE)
  expect_true(any(grepl(range_warn, warns_of(
    centile_fan_values(m_cs, far, "Age", centiles = 0.5, fit_data = d)), fixed = TRUE)))

  # score_centiles() runs its own check against fit_data: warned once, not twice
  w <- warns_of(score_centiles(m, out, fit_data = d, datafree = FALSE))
  expect_equal(sum(grepl(range_warn, w, fixed = TRUE)), 1)

  # the rebuilt path keeps its own per-term warning instead
  w <- warns_of(centile_fan_values(m, far, "Age", centiles = 0.5))
  expect_false(any(grepl(range_warn, w, fixed = TRUE)))
  expect_true(any(grepl("do not extrapolate", w)))
})

test_that("bootstrap models skip check_range(), with one generic warning per call", {
  f <- datafree_fixture(); d <- f$d; m <- f$m
  grid <- suppressMessages(sim_grid(d, "Age", "Sex", m))
  set.seed(3)
  quiet(bl <- suppressWarnings(bootstrap_gamlss(m, df = d, B = 5, type = "resample")))
  warns_of <- function(expr) {
    w <- character()
    withCallingHandlers(expr,
      warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") },
      message = function(c) invokeRestart("muffleMessage"))
    w
  }
  range_warn <- "outside the numeric range"
  skip_warn  <- "skipping check_range() - resampling often misses extreme values"

  # not vacuous: predicted one by one, most resamples miss the grid's extremes
  n_out <- sum(vapply(bl, function(b) any(grepl(range_warn, warns_of(
    centile_fan_values(b, grid, "Age", centiles = 0.5, fit_data = b$call$data,
                       datafree = FALSE)), fixed = TRUE)), logical(1)))
  expect_gt(n_out, 0)

  runs <- list(
    gamlss_ci        = function(datafree) gamlss_ci(bl, "Age", "Sex", sim_data_list = grid, datafree = datafree),
    gamlss_ci_sigma  = function(datafree) gamlss_ci(bl, "Age", "Sex", sim_data_list = grid,
                                            moment = "sigma", datafree = datafree),
    peak_ci          = function(datafree) peak_ci(bl, "Age", "Sex", sim_data_list = grid, datafree = datafree),
    get_median_diffs = function(datafree) get_median_diffs(m, d, "Age", "Sex", boot_list = bl,
                                                   sim_data_list = grid, datafree = datafree),
    plot_centile_cis = function(datafree) plot_centile_cis(m, d, "Age", "Sex", boot_list = bl,
                                                   sim_data_list = grid, datafree = datafree),
    plot_sigma_cis   = function(datafree) plot_sigma_cis(m, d, "Age", "Sex", boot_list = bl,
                                                 sim_data_list = grid, datafree = datafree))
  for (nm in names(runs)) {
    w <- warns_of(runs[[nm]](FALSE))
    expect_equal(sum(grepl(skip_warn, w, fixed = TRUE)), 1, info = nm)
    expect_false(any(grepl(range_warn, w, fixed = TRUE)), info = nm)
    # the option is restored afterwards
    expect_null(getOption("gamlssTools.range_check"), info = nm)
  }

  # the rebuilt path skips its own per-term pb()/pvc() warnings instead
  pb_skip <- "skipping out-of-range warnings for pb()/pvc() terms - resampling often misses"
  n_pb <- sum(vapply(bl, function(b) any(grepl("do not extrapolate", warns_of(
    centile_fan_values(b, grid, "Age", centiles = 0.5)), fixed = TRUE)), logical(1)))
  expect_gt(n_pb, 0)      # not vacuous: predicted one by one, some resamples do warn
  for (nm in names(runs)) {
    w <- warns_of(runs[[nm]](TRUE))
    expect_equal(sum(grepl(pb_skip, w, fixed = TRUE)), 1, info = nm)
    expect_false(any(grepl(skip_warn, w, fixed = TRUE)), info = nm)
    expect_false(any(grepl("do not extrapolate", w, fixed = TRUE)), info = nm)
    expect_null(getOption("gamlssTools.range_check"), info = nm)
  }
  # no pb()/pvc() terms: nothing to skip, so no warning
  m_lin <- gamlss::gamlss(Pheno ~ Age + Sex, sigma.formula = ~ Age, data = d,
                          family = "BCCG", trace = FALSE)
  set.seed(3)
  quiet(bl_lin <- suppressWarnings(bootstrap_gamlss(m_lin, df = d, B = 2, type = "resample")))
  w <- warns_of(gamlss_ci(bl_lin, "Age", "Sex", sim_data_list = grid))
  expect_false(any(grepl("skipping", w, fixed = TRUE)))

  # only the bootstrap models skip it: the original model is still checked
  seen <- new.env(); seen$log <- list()
  orig <- .predictAll_range_check
  testthat::local_mocked_bindings(
    .predictAll_range_check = function(object, newdata, data) {
      seen$log[[length(seen$log) + 1]] <- list(
        original = identical(object, m),
        on = !isFALSE(getOption("gamlssTools.range_check", TRUE)))
      orig(object, newdata, data)
    }, .package = "gamlssTools")
  quiet(suppressWarnings(get_median_diffs(m, d, "Age", "Sex", boot_list = bl,
                                          sim_data_list = grid, datafree = FALSE)))
  original <- vapply(seen$log, `[[`, logical(1), "original")
  on       <- vapply(seen$log, `[[`, logical(1), "on")
  expect_true(any(original))
  expect_true(all(on[original]))
  expect_true(all(!on[!original]))
})
