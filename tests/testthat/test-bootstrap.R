# bootstrap_gamlss(), ci_diffs() and peak_ci() regressions

skip_if_not_installed("gamlss")

boot_data <- function() {
  set.seed(3)
  d <- data.frame(Age = runif(300, 1, 20), Study = factor(rep(c("A", "B", "C"), c(80, 100, 120))))
  d$Pheno <- 5 + log(d$Age) + rnorm(300, 0, 0.5)
  d
}

test_that("LOSO leaves each level out exactly once", {
  d <- boot_data()
  m <- gamlss::gamlss(Pheno ~ Age, data = d, trace = FALSE)
  foreach::registerDoSEQ()
  boots <- suppressMessages(bootstrap_gamlss(m, d, type = "LOSO", group_var = "Study"))
  expect_length(boots, 3)
  expect_equal(vapply(boots, function(x) x$N, numeric(1)),
               as.numeric(nrow(d) - table(d$Study)))
  left_out <- vapply(boots, function(x) setdiff(levels(d$Study), unique(as.character(x$call$data$Study))),
                     character(1))
  expect_equal(left_out, c("A", "B", "C"))
})

test_that("bootstrap refits keep the model's own control settings", {
  d <- boot_data()
  m <- gamlss::gamlss(Pheno ~ Age, data = d, trace = FALSE,
                      control = gamlss::gamlss.control(n.cyc = 123, trace = FALSE))
  foreach::registerDoSEQ()
  boots <- bootstrap_gamlss(m, d, B = 2)
  expect_equal(vapply(boots, function(x) x$control$n.cyc, numeric(1)), c(123, 123))
  expect_false(any(vapply(boots, function(x) x$control$trace, logical(1))))
})

test_that("a failed refit is dropped with a warning, not fatal", {
  d <- boot_data()
  m <- gamlss::gamlss(Pheno ~ Age, data = d, trace = FALSE)
  foreach::registerDoSEQ()
  bad <- d
  bad$Age[1:2] <- NA     # in study A: gamlss refuses NA covariates, so only
                         # the refit that leaves A out succeeds
  expect_warning(boots <- suppressMessages(bootstrap_gamlss(m, bad, type = "LOSO", group_var = "Study")),
                 "2 of 3 bootstrap refits failed")
  expect_length(boots, 1)
})

test_that("ci_diffs() works on pointwise and simultaneous CIs", {
  x <- 1:5
  pw <- list(a = data.frame(Age = x, lower = x, med = x + 1, upper = x + 2),
             b = data.frame(Age = x, lower = x + c(0, 0, 3, 3, 3), med = x + 4, upper = x + 5))
  out <- ci_diffs(pw)
  expect_equal(out$sig_diff, c(FALSE, FALSE, TRUE, TRUE, TRUE))
  sim <- lapply(pw, function(z) z[, c("Age", "lower", "upper")])
  out2 <- ci_diffs(sim)
  expect_equal(out2$sig_diff, out$sig_diff)
  expect_false("med_A" %in% names(out2))
})

test_that("peak_ci(moment = 'sigma') stops with a clear message", {
  expect_error(peak_ci(list(), x_var = "Age", moment = "sigma"), "mu\" only")
})
