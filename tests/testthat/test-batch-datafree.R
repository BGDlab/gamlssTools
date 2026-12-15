# New levels of `batch_term` for gamlss fits are scored data-free: the batch
# effect is dropped with predict_params(drop.term = batch_term) and re-estimated
# from the batch's reference rows by gamlss2charts' predict_score() list method.
# These tests need that list method (see helper-batch.R).

skip_if_not_installed("gamlss")

# score one new batch by hand, the way the sex_mod_braincharts pipeline's
# score_rows() does, to check score_centiles() against
manual_batch_cent <- function(m, rows, ref = NULL, batch = "Study", which = NULL) {
  params <- list(new = predict_params(m, rows, drop.term = batch))
  args <- list(newdata = rows, feat = as.character(m$mu.terms[[2]]), family = m$family[1],
               type = "cent", adjust = TRUE,
               which.params = if (is.null(which)) .batch_moments(m, batch) else which,
               scale = "link")
  if (!is.null(ref)) {
    params$ref <- predict_params(m, ref, drop.term = batch)
    args$refdata <- ref
  }
  do.call(gamlss2charts::predict_score, c(list(params), args))
}

random_fit <- function() cached("batch_random_NO", fit_batch_random(batch_data()$train))

test_that("new batches match a manual predict_params() + predict_score() call", {
  skip_if_no_charts_dev()
  s <- batch_data()
  m <- random_fit()
  cent <- suppressWarnings(score_centiles(m, s$all, batch_term = "Study"))
  for (b in c("D", "E")) {
    i <- which(s$all$Study == b)
    expect_equal(cent[i], manual_batch_cent(m, s$all[i, ]), tolerance = 1e-12)
  }
})

test_that("a sanitized model scores new batches with no fit_data, as the raw model does", {
  skip_if_no_charts_dev()
  s <- batch_data()
  m <- random_fit()
  clean <- suppressWarnings(sanitize_gamlss(m, fit_data = s$train))
  raw  <- suppressWarnings(score_centiles(m, s$all, batch_term = "Study"))
  sani <- suppressWarnings(score_centiles(clean, s$all, batch_term = "Study"))
  expect_equal(sani, raw, tolerance = 1e-10)
  expect_false(anyNA(sani))
})

test_that("reference rows: only they set the batch's offset", {
  skip_if_no_charts_dev()
  s <- batch_data()
  d <- add_dx(s$all)
  m <- random_fit()
  cent <- suppressWarnings(score_centiles(m, d, batch_term = "Study", ref_data = ~ dx == "CN"))
  i <- which(d$Study == "D")
  ref <- d[i, ][d$dx[i] == "CN", ]
  expect_equal(cent[i], manual_batch_cent(m, d[i, ], ref = ref), tolerance = 1e-12)
  # controls of a new batch recentre, its shifted cases stay shifted
  z <- qnorm(cent)
  expect_lt(abs(mean(z[i][d$dx[i] == "CN"])), 0.25)
  expect_gt(mean(z[i][d$dx[i] == "PT"]), 1)
})

test_that("row order is preserved with new batches scattered through the data", {
  skip_if_no_charts_dev()
  s <- batch_data()
  m <- random_fit()
  perm <- sample(nrow(s$all))
  a <- suppressWarnings(score_centiles(m, s$all, batch_term = "Study"))
  b <- suppressWarnings(score_centiles(m, s$all[perm, ], batch_term = "Study"))
  expect_equal(b, a[perm])
})

test_that("a fixed batch factor in sigma is re-estimated too (which.params)", {
  skip_if_no_charts_dev()
  s <- batch_data()
  m <- gamlss::gamlss(Pheno ~ pb(Age) + Sex + Study, sigma.formula = ~ Study,
                      data = s$train, trace = FALSE)
  expect_identical(.batch_moments(m, "Study"), c("mu", "sigma"))
  cent <- suppressWarnings(score_centiles(m, s$all, batch_term = "Study"))
  i <- which(s$all$Study == "E")
  expect_equal(cent[i], manual_batch_cent(m, s$all[i, ]), tolerance = 1e-12)
  # re-estimating mu alone differs
  expect_false(isTRUE(all.equal(cent[i], manual_batch_cent(m, s$all[i, ], which = "mu"))))
})

test_that("a numeric-by pvc() model scores new batches", {
  skip_if_no_charts_dev()
  d <- sim_pvc(600)
  d$Study <- factor(rep(c("A", "B", "C"), each = 200))
  d$y <- d$y * c(A = 1, B = 1.2, C = 0.8)[as.character(d$Study)]
  train <- droplevels(d[d$Study != "C", ])
  m <- fit_pvc(y ~ pvc(x, by = z) + random(Study), d = train)
  skip_if_not(isTRUE(m$converged), "pvc fixture did not converge")
  clean <- suppressWarnings(sanitize_gamlss(m, fit_data = train))
  cent <- suppressWarnings(score_centiles(clean, d, batch_term = "Study"))
  i <- which(d$Study == "C")
  expect_false(anyNA(cent))
  expect_equal(cent[i], suppressWarnings(manual_batch_cent(clean, d[i, ])), tolerance = 1e-12)
  # within its own batch, scores of a new site should look like N(0,1)
  expect_lt(abs(mean(qnorm(cent[i]))), 0.2)
})

test_that("batch interactions and smooths by batch are refused", {
  skip_if_no_charts_dev()
  s <- batch_data()
  m_int <- gamlss::gamlss(Pheno ~ Age + random(Study), sigma.formula = ~ Study:Age,
                          data = s$train, trace = FALSE)
  suppressWarnings(expect_error(score_centiles(m_int, s$all, batch_term = "Study"), "only random\\(Study\\)"))
  m_by <- suppressWarnings(gamlss::gamlss(Pheno ~ pb(Age, by = Study), data = s$train,
                                          trace = FALSE))
  expect_error(.batch_moments(m_by, "Study"), "only random\\(Study\\)")
})

test_that("a link that differs from gamlss2's for the family is refused", {
  skip_if_no_charts_dev()
  s <- batch_data()
  m <- gamlss::gamlss(Pheno ~ Age + random(Study), family = gamlss.dist::NO(mu.link = "log"),
                      data = s$train, trace = FALSE)
  suppressWarnings(expect_error(score_centiles(m, s$all, batch_term = "Study"), "link 'log' differs"))
})

test_that("random(Study):x does not make Study's levels 'known'", {
  expect_true(.is_random_batch("random(Study)", "Study"))
  expect_true(.is_random_batch("random(x = Study, lambda = 2)", "Study"))
  expect_false(.is_random_batch("random(Study):Age", "Study"))
  expect_false(.is_random_batch("random(Site)", "Study"))
  expect_false(.is_random_batch("pb(Age)", "Study"))
})

test_that("models that can't be rebuilt fall back to fit_data, or stop without it", {
  skip_if_no_charts_dev()
  s <- batch_data()
  m <- gamlss::gamlss(Pheno ~ poly(Age, 2) + Study, data = s$train, trace = FALSE)
  expect_false(.datafree_eligible_gamlss(m, drop.term = "Study"))
  suppressWarnings(expect_error(score_centiles(m, s$all, batch_term = "Study"), "fitting data|fit_data"))
  cent <- suppressWarnings(score_centiles(m, s$all, batch_term = "Study", fit_data = s$train))
  expect_false(anyNA(cent))
})

test_that("centile_coverage(batch_term = ) scores a sanitized model data-free", {
  skip_if_no_charts_dev()
  s <- batch_data()
  clean <- suppressWarnings(sanitize_gamlss(random_fit(), fit_data = s$train))
  cov <- suppressWarnings(centile_coverage(clean, s$all, plot = FALSE, batch_term = "Study",
                                           test = NULL))
  expect_true(is.data.frame(cov) || is.list(cov))
})
