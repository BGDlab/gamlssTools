# plotting functions must work on their own defaults, and title plots by model

skip_if_not_installed("gamlss")

iris_fit <- function() cached("plot_iris", gamlss::gamlss(Sepal.Width ~ Sepal.Length + Species,
                                                           sigma.formula = ~ Sepal.Length,
                                                           data = iris, trace = FALSE))

quiet <- function(expr) {
  r <- NULL
  suppressWarnings(suppressMessages(utils::capture.output(r <- expr)))
  r
}

test_that("plot_sigma() works with no color_var and titles by the response", {
  iris_model <- iris_fit()
  p <- quiet(plot_sigma(iris_model, iris, "Sepal.Length"))
  expect_s3_class(p, "ggplot")
  expect_identical(p$labels$title, "Sepal.Width")
})

test_that("centile_fan_resid() works on its defaults", {
  iris_model <- iris_fit()
  p <- quiet(centile_fan_resid(iris_model, iris, "Sepal.Length", resid_effect = "Species",
                               datafree = FALSE))
  expect_s3_class(p, "ggplot")
  expect_error(centile_fan_resid(iris_model, iris, "Sepal.Length", resid_effect = "Petal.Width"),
               "not found: Petal.Width")
})

test_that("wrappers title plots with the caller's model name", {
  iris_model <- iris_fit()
  p <- quiet(centile_fan_minimal(iris_model, iris, "Sepal.Length"))
  expect_identical(p$labels$title, "iris_model")
  p2 <- quiet(centile_fan_minimal(iris_model, iris, "Sepal.Length", title = "mine"))
  expect_identical(p2$labels$title, "mine")
})

test_that("CI plots take both ci_type options", {
  iris_model <- iris_fit()
  foreach::registerDoSEQ()
  set.seed(1)
  boots <- quiet(bootstrap_gamlss(iris_model, iris, B = 3))
  for (ct in c("pointwise", "simultaneous")) {
    expect_s3_class(quiet(plot_centile_cis(iris_model, iris, "Sepal.Length", "Species",
                                           boot_list = boots, ci_type = ct)), "ggplot")
    expect_s3_class(quiet(plot_sigma_cis(iris_model, iris, "Sepal.Length", "Species",
                                         boot_list = boots, ci_type = ct)), "ggplot")
  }
  expect_error(plot_sigma_cis(iris_model, iris, "Sepal.Length", "Species", boot_list = boots,
                              ci_type = "sliding"), "should be one of")
})

test_that("plot_centile_deriv() finds the median derivative column", {
  iris_model <- iris_fit()
  expect_s3_class(quiet(plot_centile_deriv(iris_model, iris, "Sepal.Length", "Species")), "ggplot")
  d <- data.frame(deriv_0.5 = c(1, 3, 2), Age = 1:3)
  expect_equal(age_at_peak(d, x_var = "Age")$Age, 2)
})
