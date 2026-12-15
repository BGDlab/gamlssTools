# predict_params(): the exported data-free parameter predictor

test_that("link and response scales match the internal rebuild", {
  fx <- datafree_fixture()
  nd <- fx$d[1:40, ]
  lnk <- predict_params(fx$m, nd)
  rsp <- predict_params(fx$m, nd, type = "response")
  expect_s3_class(lnk, "data.frame")
  expect_identical(names(lnk), fx$m$parameters)
  expect_equal(nrow(lnk), nrow(nd))
  for (p in fx$m$parameters) {
    expect_equal(lnk[[p]], .lp_nodata_gamlss(fx$m, p, nd))
    expect_equal(rsp[[p]], .predictAll_nodata_gamlss(fx$m, nd)[[p]])
  }
})

test_that("response scale matches predictAll() with the fitting data", {
  fx <- datafree_fixture()
  nd <- fx$d[1:40, ]
  pA <- gamlss::predictAll(fx$m, newdata = nd, data = fx$d, type = "response")
  rsp <- predict_params(fx$m, nd, type = "response")
  for (p in fx$m$parameters) expect_equal(rsp[[p]], pA[[p]], tolerance = 1e-6)
})

test_that("drop.term removes exactly a random() effect's BLUP", {
  fx <- datafree_fixture()
  nd <- fx$d[1:40, ]
  full <- predict_params(fx$m, nd)
  drop <- predict_params(fx$m, nd, drop.term = "Study")
  sm   <- colnames(fx$m$mu.s)
  blup <- gamlss::getSmo(fx$m, "mu", which = match("random(Study)", sm))$coef
  expect_equal(full$mu - drop$mu, as.numeric(blup[as.character(nd$Study)]))
  # sigma has no Study term, so it is untouched
  expect_equal(full$sigma, drop$sigma)
})

test_that("drop.term on a fixed factor sets it to the reference level", {
  d <- sim_datafree()
  m <- gamlss::gamlss(Pheno ~ pb(Age) + random(Study), sigma.formula = ~ Study,
                      data = d, family = "BCCG", trace = FALSE)
  nd <- d[1:40, ]
  drop <- predict_params(m, nd, drop.term = "Study")
  # one constant sigma baseline: the intercept, i.e. the reference study
  expect_equal(drop$sigma, rep(unname(coef(m, "sigma")[1]), nrow(nd)))
  full <- predict_params(m, nd)
  cf   <- c(0, coef(m, "sigma")[-1])
  expect_equal(full$sigma - drop$sigma, unname(cf[as.integer(nd$Study)]))
})

test_that("drop.term accepts levels not seen in the fit", {
  fx <- datafree_fixture()
  nd <- fx$d[1:10, ]
  nd$Study <- factor("NEW")
  expect_no_warning(out <- predict_params(fx$m, nd, drop.term = "Study"))
  expect_false(anyNA(out$mu))
  # without drop.term the unseen level falls back to the population, with a warning
  expect_warning(predict_params(fx$m, nd), "not seen in the fit")
})

test_that("a sanitized model predicts the same as the original", {
  fx <- datafree_fixture()
  quiet(clean <- sanitize_gamlss(fx$m, fit_data = fx$d))
  nd <- fx$d[1:40, ]
  expect_equal(predict_params(clean, nd, drop.term = "Study"),
               predict_params(fx$m, nd, drop.term = "Study"))
})

test_that("numeric-by pvc() needs its training mean, taken from fit_data", {
  d <- sim_pvc()
  m <- fit_pvc(y ~ pvc(x, by = z), d = d)
  nd <- d[1:30, ]
  expect_error(predict_params(m, nd), "training mean")
  out <- predict_params(m, nd, fit_data = d)
  ref <- .lp_nodata_gamlss(.pvc_fill_by_means(m, d), "mu", nd)
  expect_equal(out$mu, ref)
  # a model sanitized with fit_data carries it
  quiet(clean <- sanitize_gamlss(m, fit_data = d))
  expect_equal(predict_params(clean, nd)$mu, out$mu)
})

test_that("unsupported models are refused, never sent to predictAll()", {
  d <- sim_datafree()
  m <- gamlss::gamlss(Pheno ~ cs(Age), data = d, family = "NO", trace = FALSE)
  expect_error(predict_params(m, d[1:5, ]), "can't be reconstructed")
  expect_error(predict_params(m, d[1:5, ], fit_data = d), "can't be reconstructed")
})

test_that("bad arguments are refused", {
  fx <- datafree_fixture()
  expect_error(predict_params(fx$m, fx$d, drop.term = c("a", "b")), "single variable")
  expect_error(predict_params(fx$m, fx$d, type = "terms"))
  expect_error(predict_params(lm(Pheno ~ Age, fx$d), fx$d), "gamlss")
})

# drop.term must remove a fixed factor's whole contribution, whatever its coding
sim_batch_fixed <- function(n = 300, seed = 1) {
  set.seed(seed)
  d <- data.frame(Age = runif(n, 1, 20), Study = factor(rep(c("A", "B", "C"), each = n / 3)),
                  Scanner = rnorm(n))
  d$Pheno <- 5 + log(d$Age) + c(A = 0, B = 1, C = 2)[as.character(d$Study)] +
    0.3 * d$Scanner + rnorm(n, 0, 0.5)
  d
}

test_that("drop.term zeroes a contr.sum factor (not its first level)", {
  d <- sim_batch_fixed()
  contrasts(d$Study) <- contr.sum(3)
  m <- gamlss::gamlss(Pheno ~ Age + Study, data = d, trace = FALSE)
  nd <- data.frame(Age = c(0, 1), Study = c("A", "C"))
  drop <- predict_params(m, nd, drop.term = "Study")
  b <- coef(m, "mu")
  expect_equal(drop$mu, unname(b["(Intercept)"] + b["Age"] * nd$Age))
})

test_that("drop.term on a no-intercept factor removes every level's intercept", {
  d <- sim_batch_fixed()
  m <- gamlss::gamlss(Pheno ~ 0 + Study + Age, data = d, trace = FALSE)
  nd <- data.frame(Age = c(2, 3), Study = c("B", "C"))
  drop <- predict_params(m, nd, drop.term = "Study")
  expect_equal(drop$mu, unname(coef(m, "mu")["Age"] * nd$Age))
})

test_that("a numeric drop.term is removed, present in newdata or not", {
  d <- sim_batch_fixed()
  m <- gamlss::gamlss(Pheno ~ Age + Scanner, data = d, trace = FALSE)
  nd <- d[1:5, ]
  b <- coef(m, "mu")
  want <- unname(b["(Intercept)"] + b["Age"] * nd$Age)
  expect_equal(predict_params(m, nd, drop.term = "Scanner")$mu, want)
  expect_equal(predict_params(m, nd[, c("Age", "Pheno")], drop.term = "Scanner")$mu, want)
})

test_that("drop.term removes an interaction involving it", {
  d <- sim_batch_fixed()
  m <- gamlss::gamlss(Pheno ~ Age * Scanner, data = d, trace = FALSE)
  nd <- d[1:5, ]
  b <- coef(m, "mu")
  expect_equal(predict_params(m, nd, drop.term = "Scanner")$mu,
               unname(b["(Intercept)"] + b["Age"] * nd$Age))
})

test_that(".cache_specs() changes nothing about the predictions", {
  set.seed(8)
  d <- data.frame(Age = runif(400, 1, 20), Sex = factor(sample(c("F", "M"), 400, TRUE)))
  d$Pheno <- 5 + log(d$Age) + 0.3 * (d$Sex == "M") + rnorm(400, 0, 0.3)
  m <- gamlss::gamlss(Pheno ~ pb(Age) + pvc(Age, by = Sex), sigma.formula = ~ pb(Age),
                      data = d, trace = FALSE)
  cached <- .cache_specs(m)
  expect_true(isTRUE(attr(cached, "specs_cached")))
  expect_false(is.null(cached$mu.coefSmo[[1]]$spec))
  expect_identical(predict_params(cached, d[1:50, ]), predict_params(m, d[1:50, ]))
  # the caller's object is untouched
  expect_null(m$mu.coefSmo[[1]]$spec)
})

test_that("plot_sigma() falls back to df for a model it can't rebuild", {
  d <- iris
  m <- gamlss::gamlss(Sepal.Width ~ poly(Sepal.Length, 2), sigma.formula = ~ Sepal.Length,
                      data = d, trace = FALSE)
  expect_warning(p <- suppressMessages(plot_sigma(m, d, "Sepal.Length")),
                 "using `df` as the fitting data")
  expect_s3_class(p, "ggplot")
})
