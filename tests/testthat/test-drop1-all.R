skip_if_not_installed("gamlss")

test_that("drop1_all() skips intercept-only moments and leaves globalenv alone", {
  d <- iris
  fit <- function(dat) gamlss::gamlss(Sepal.Width ~ Sepal.Length + Species, data = dat, trace = FALSE)
  m <- fit(d)
  before <- ls(globalenv(), all.names = TRUE)
  out <- suppressMessages(drop1_all(m, fit_data = d))
  expect_setequal(out$Term, c("Sepal.Length", "Species"))
  expect_true(all(grepl("Mu", out$Moment, ignore.case = TRUE)))
  expect_identical(ls(globalenv(), all.names = TRUE), before)
  expect_message(drop1_all(m, fit_data = d), "skipping sigma")
})
