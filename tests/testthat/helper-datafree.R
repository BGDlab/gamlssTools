# Shared fixtures for the data-free prediction tests.

# Fixtures that cost a model fit are built once per test run and reused. Tests
# never modify them in place (R copies on modify), so sharing them is safe.
.fixture_cache <- new.env(parent = emptyenv())
cached <- function(key, expr) {
  if (!exists(key, envir = .fixture_cache, inherits = FALSE))
    assign(key, expr, envir = .fixture_cache)
  get(key, envir = .fixture_cache, inherits = FALSE)
}

# Run `expr` with its messages and printed output silenced. Assignments written
# inside it (quiet(p <- f())) still land in the caller.
quiet <- function(expr) suppressMessages(utils::capture.output(res <- expr))

# A dataset with a smooth age effect, a fixed factor (Sex) and a grouping factor
# (Study) suitable for a random() effect.
sim_datafree <- function(n = 500, seed = 42) {
  set.seed(seed)
  d <- data.frame(
    Age   = runif(n, 1, 20),
    Sex   = factor(sample(c("M", "F"), n, TRUE)),
    Study = factor(sample(c("A", "B", "C"), n, TRUE))
  )
  d$Pheno <- 5 + log(d$Age) + (d$Sex == "M") * 0.4 + rnorm(n, 0, 0.5)
  d
}

# The workhorse model of the data-free and sanitize tests: a pb() smooth, a
# fixed factor and a random() effect, with a smooth in sigma too.
fit_datafree_model <- function(d) {
  gamlss::gamlss(Pheno ~ pb(Age) + Sex + random(Study),
                 sigma.formula = ~ pb(Age),
                 data = d, family = "BCCG", trace = FALSE)
}

# sim_datafree() and fit_datafree_model() on it, fitted once per test run.
datafree_fixture <- function() cached("datafree", {
  d <- sim_datafree()
  list(d = d, m = fit_datafree_model(d))
})

# Centiles computed the "gold" way: predictAll() WITH the original data.
gold_centiles <- function(model, data) {
  pA <- gamlss::predictAll(model, newdata = data, data = data, type = "response")
  pfun <- get(paste0("p", model$family[1]))
  args <- list(q = data[[as.character(model$mu.terms[[2]])]], mu = pA$mu)
  for (p in c("sigma", "nu", "tau")) if (!is.null(pA[[p]])) args[[p]] <- pA[[p]]
  do.call(pfun, args)
}

# The fit's own link-scale predictor for parameter p, X %*% coef + rowSums(s):
# exactly what rebuilt pb()/pvc() terms must reproduce on the training rows.
fit_lp <- function(m, p) {
  S  <- m[[paste0(p, ".s")]]
  lp <- drop(m[[paste0(p, ".x")]] %*% .zap_aliased(coef(m, p)))
  if (!is.null(S)) lp <- lp + rowSums(S)
  unname(lp)
}

# A dataset and GA fit for the pvc() tests: x is the smoothing covariate, z a
# numeric and g a factor candidate for pvc(by = ).
sim_pvc <- function(n = 400, seed = 1) {
  set.seed(seed)
  d <- data.frame(x = runif(n, 0, 10), z = rnorm(n, 5, 2),
                  g = factor(sample(c("a", "b", "c"), n, TRUE)))
  d$y <- exp(0.5 + 0.1 * sin(d$x) * d$z + 0.1 * as.numeric(d$g) + rnorm(n, 0, 0.1))
  d
}

# Like sim_pvc() but with a right-skewed z and a z-scaled curve in sigma too, so
# pvc(x, by = z) selects an interior lambda under every method. For a numeric
# by, gamlss's GAIC criterion compares the raw partial residual (not y / by) with
# the slope curve; with a symmetric z that favours a flat curve and lambda hits
# its 1e7 cap, and even with a skewed z it often hits 1e-7 or 1e7. The seed is
# chosen so ML, GAIC and GCV all land between 1 and 1e5, in mu and sigma, with
# and without a linear z term.
sim_pvc_skewed <- function(n = 400, seed = 32) {
  set.seed(seed)
  d  <- data.frame(x = runif(n, 0, 10), z = rgamma(n, 2, 0.5))
  zc <- d$z - mean(d$z)
  d$y <- gamlss.dist::rGA(n, mu = exp(0.5 + 0.05 * d$z + 0.3 * sin(d$x) * zc),
                          sigma = exp(-1 + 0.2 * cos(d$x) * zc))
  d
}

fit_pvc <- function(formula, sigma.formula = ~1, d) {
  # n.cyc above gamlss's default 20: y ~ pvc(x, by = z), ~ pvc(x) needs 42 cycles,
  # and an unconverged fit can't be rebuilt or sanitized. Fits that converge
  # sooner stop at the same point either way.
  suppressWarnings(gamlss::gamlss(formula, sigma.formula = sigma.formula, data = d,
                                  family = "GA", trace = FALSE,
                                  control = gamlss::gamlss.control(n.cyc = 100, trace = FALSE)))
}
