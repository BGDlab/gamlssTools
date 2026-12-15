# clamp_centiles(), centile_to_z(), centile validation and level averaging

test_that("clamping is symmetric in z", {
  z <- suppressWarnings(centile_to_z(c(0, 1)))
  expect_equal(z[1], -z[2])
  expect_equal(z[2], stats::qnorm(1 - 2^-53))
  expect_warning(clamp_centiles(c(0, 0.5, 1, NA)), "2 centile")
  expect_identical(clamp_centiles(c(0.2, NA), warn = TRUE), c(0.2, NA))
  # values inside the bounds are untouched
  expect_identical(clamp_centiles(c(1e-10, 0.5, 1 - 1e-10)), c(1e-10, 0.5, 1 - 1e-10))
})

test_that("score_centiles() caps z symmetrically", {
  skip_if_not_installed("gamlss")
  d <- data.frame(x = 1:100, y = rnorm(100))
  m <- gamlss::gamlss(y ~ x, data = d, trace = FALSE)
  far <- data.frame(x = c(50, 50), y = c(-1e6, 1e6))
  sc <- suppressWarnings(score_centiles(m, far, standardize = TRUE))
  expect_equal(sc$std_score[1], -sc$std_score[2])
  expect_true(all(is.finite(sc$std_score)))
})

test_that("centiles must lie strictly between 0 and 1", {
  skip_if_not_installed("gamlss")
  m <- gamlss::gamlss(Sepal.Width ~ Sepal.Length, data = iris, trace = FALSE)
  grid <- list(all = data.frame(Sepal.Length = 5:7))
  for (bad in list(c(0, 0.5), c(0.5, 1), c(0.5, NA), numeric()))
    expect_error(suppressMessages(centile_fan_values(m, grid, "Sepal.Length", centiles = bad)),
                 "strictly between 0 and 1")
})

test_that("average_over refuses grids with different x, and keeps x unaveraged", {
  a <- data.frame(cent_0.5 = 1:3, Age = 1:3)
  b <- data.frame(cent_0.5 = 4:6, Age = 4:6)
  expect_error(.average_grids(list(a, b), "Age"), "different `Age`")
  b$Age <- 1:3
  out <- .average_grids(list(a, b), "Age")
  expect_equal(out$Age, 1:3)
  expect_equal(out$cent_0.5, c(2.5, 3.5, 4.5))
})

test_that("age_at_peak() takes the median, not cent_0.55, and finds x by name", {
  df <- data.frame(Age = 1:5, cent_0.55 = c(9, 9, 9, 9, 10), cent_0.5 = c(1, 5, 2, 1, 0))
  pk <- age_at_peak(df, x_var = "Age")
  expect_equal(pk$Age, 2)
  expect_equal(pk$y, 5)
  d <- get_derivatives(df, x_var = "Age")
  expect_equal(d$Age, 1:5)
  expect_setequal(names(d), c("Age", "deriv_0.55", "deriv_0.5"))
})

test_that("sim_grid() keeps a non-model factor_var, levels in order, inclusive x_range", {
  skip_if_not_installed("gamlss")
  d <- iris
  d$grp <- factor(rep(c("z", "a"), 75), levels = c("z", "a"))
  m <- gamlss::gamlss(Sepal.Width ~ Sepal.Length, data = d, trace = FALSE)
  g <- suppressWarnings(sim_grid(d, "Sepal.Length", "grp", m,
                                 x_range = c(min(d$Sepal.Length), 6, max(d$Sepal.Length))))
  expect_named(g, c("z", "a"))
  expect_equal(g$z$Sepal.Length, c(min(d$Sepal.Length), 6, max(d$Sepal.Length)))
  expect_true(is.factor(g$a$grp))
  expect_identical(levels(g$a$grp), c("z", "a"))
})
