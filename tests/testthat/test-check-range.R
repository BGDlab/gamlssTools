# check_range() reports every column of new_df not covered by old_df, in one
# warning, rather than stopping at the first.

ref <- data.frame(age = c(1, 5, 10), bmi = c(18, 22, 30),
                  site = factor(c("A", "B", "C")), sex = c("F", "M", "F"))

test_that("covered data passes silently", {
  expect_no_warning(ok <- check_range(ref, ref[c(1, 3), ]))
  expect_true(ok)
  # NA values in new data don't count against the range
  nd <- ref; nd$age[2] <- NA
  expect_true(check_range(ref, nd))
})

test_that("every out-of-range column is reported, in one warning", {
  nd <- ref
  nd$age <- c(0, 5, 12)                 # both ends
  nd$bmi <- c(18, 22, 35)               # top end
  nd$site <- factor(c("A", "D", "E"))   # new levels
  nd$sex <- c("F", "M", "X")            # new character value

  w <- character()
  res <- withCallingHandlers(check_range(ref, nd), warning = function(c) {
    w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning")
  })
  expect_false(res)
  expect_length(w, 1)
  expect_match(w, "outside the numeric range: age \\(new 0 to 12; reference 1 to 10\\); bmi \\(new 18 to 35; reference 18 to 30\\)")
  expect_match(w, "new categorical values: site \\(D, E\\); sex \\(X\\)")
})

test_that("missing and unsupported columns are listed alongside range problems", {
  r2 <- ref; r2$flag <- c(TRUE, FALSE, TRUE)
  nd <- ref[, c("age", "site", "sex")]; nd$age <- c(1, 5, 11); nd$flag <- TRUE
  expect_warning(res <- check_range(r2, nd), "outside the numeric range: age")
  expect_false(res)
  w <- tryCatch(check_range(r2, nd), warning = conditionMessage)
  expect_match(w, "not found in new data: bmi")
  expect_match(w, "unsupported column type: flag")
})

test_that("a long list of new categorical values is truncated", {
  nd <- data.frame(site = letters[1:10])
  w <- tryCatch(check_range(data.frame(site = "z"), nd), warning = conditionMessage)
  expect_match(w, "site \\(a, b, c, d, e, \\.\\.\\. \\(10 in all\\)\\)")
})
