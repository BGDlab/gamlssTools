# Shared fixtures for the out-of-sample (`batch_term`) scoring tests.
#
# For gamlss fits, new levels of `batch_term` are scored data-free: the batch
# effect is dropped with predict_params() and re-estimated by gamlss2charts'
# predict_score() list method, which needs `which.params` and `scale` (the
# megardn/gamlss2charts@8ce3166 PR build). See ?gamlssTools-optional.

# TRUE only when the installed gamlss2charts has the predict_score() list method
# that score_centiles.gamlss() uses for new batch levels.
has_gamlss2charts_dev <- function() {
  if (!requireNamespace("gamlss2charts", quietly = TRUE) ||
      !requireNamespace("gamlss2", quietly = TRUE)) return(FALSE)
  f <- tryCatch(utils::getS3method("predict_score", "list",
                                   envir = asNamespace("gamlss2charts"), optional = TRUE),
                error = function(e) NULL)
  !is.null(f) && all(c("which.params", "scale") %in% names(formals(f)))
}

skip_if_no_charts_dev <- function() {
  testthat::skip_if_not(
    has_gamlss2charts_dev(),
    "needs gamlss2charts' predict_score() list method: remotes::install_github(\"megardn/gamlss2charts@8ce3166\")"
  )
}

# gamlss2 fits go through predict_score.gamlss2(), which (in gamlss2charts
# 0.1.1 and the 8ce3166 PR build) calls gamlss2() unqualified without importing
# it, so it only works when gamlss2 is attached. Skip rather than attach it here,
# which would hide that bug.
skip_if_no_charts_gamlss2 <- function() {
  skip_if_no_charts_dev()
  testthat::skip_if_not_installed("gamlss2")
  ok <- exists("gamlss2", envir = parent.env(asNamespace("gamlss2charts")), inherits = FALSE) ||
    "package:gamlss2" %in% search()
  testthat::skip_if_not(ok, "gamlss2charts' predict_score.gamlss2() needs gamlss2 attached (it doesn't import gamlss2())")
}

# A dataset with a smooth age effect, a fixed covariate (Sex) and a batch
# variable (Study) whose levels carry sizeable additive offsets. Sizeable
# offsets are the point: they make a failure to remove the batch effect
# visible in the centiles rather than lost in noise.
sim_batch <- function(n_per = 200,
                      studies = c("A", "B", "C", "D", "E"),
                      offsets = c(A = -1.5, B = 0, C = 1.5, D = 3, E = -3),
                      seed = 11) {
  set.seed(seed)
  n <- n_per * length(studies)
  d <- data.frame(
    Age   = runif(n, 1, 20),
    Sex   = factor(sample(c("M", "F"), n, TRUE)),
    Study = factor(rep(studies, each = n_per))
  )
  d$Pheno <- 5 + log(d$Age) + (d$Sex == "M") * 0.4 +
    offsets[as.character(d$Study)] + rnorm(n, 0, 0.5)
  # shuffle so that new-batch rows are scattered, not a contiguous block:
  # row-order bookkeeping is the easiest thing for this pathway to get wrong
  d[sample(nrow(d)), ]
}

# Split into fitting data (levels the model will know) and scoring data.
# droplevels() matters: an unused level left on the factor would still land in
# the model's xlevels and so would count as "known".
split_batch <- function(d, train_studies = c("A", "B", "C")) {
  train <- d[d$Study %in% train_studies, , drop = FALSE]
  train$Study <- droplevels(train$Study)
  rownames(train) <- NULL
  list(train = train, all = d)
}

# Fitting through a function keeps the model's call at `data = train`, a plain
# symbol, so these fixtures exercise the batch pathway rather than the
# non-symbol `data` handling in list_predictors() (covered in
# test-list-predictors.R).
fit_batch_gamlss <- function(train, family = "NO") {
  gamlss::gamlss(Pheno ~ pb(Age) + Sex + Study,
                 sigma.formula = ~ pb(Age),
                 data = train, family = family, trace = FALSE)
}

# Same design, but Study enters as a random effect rather than a fixed factor.
fit_batch_random <- function(train, family = "NO") {
  gamlss::gamlss(Pheno ~ pb(Age) + Sex + random(Study),
                 sigma.formula = ~ pb(Age),
                 data = train, family = family, trace = FALSE)
}

fit_batch_gamlss2 <- function(train) {
  gamlss2::gamlss2(Pheno ~ pb(Age) + Sex + Study | pb(Age),
                   data = train, family = gamlss.dist::NO, trace = FALSE)
}

# The default split and its fits, built once per test run (see cached() in
# helper-datafree.R). batch_data() is split_batch(sim_batch()).
batch_data    <- function() cached("batch_data", split_batch(sim_batch()))
batch_model   <- function(family = "NO") cached(paste0("batch_model_", family),
                                                fit_batch_gamlss(batch_data()$train, family))
batch_model2  <- function() cached("batch_model2", fit_batch_gamlss2(batch_data()$train))

# A diagnosis column that is deliberately *not* a model covariate: controls
# ("CN") follow the reference model, while cases carry an extra shift, and only
# in the unseen studies, so the fitting data stays untouched. Estimating a
# batch's offset from its controls alone should recentre those controls;
# estimating it from the whole batch should not.
add_dx <- function(d, cases = c("D", "E"), case_shift = 2, seed = 12) {
  set.seed(seed)
  d$dx <- factor(sample(c("CN", "PT"), nrow(d), TRUE), levels = c("CN", "PT"))
  hit <- d$dx == "PT" & d$Study %in% cases
  d$Pheno[hit] <- d$Pheno[hit] + case_shift
  d
}

# Keep every row of `d` except `level`, of which only the first `n` survive. Used
# to build a batch too thin to back its own offset, without touching the others.
thin_batch <- function(d, level = "D", n = 3) {
  lev <- which(d$Study == level)
  drop <- lev[-seq_len(min(n, length(lev)))]
  if (length(drop) == 0) return(d)
  d[-drop, , drop = FALSE]
}
