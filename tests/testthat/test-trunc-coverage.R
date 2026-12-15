test_that("trunc_coverage() drops exactly half of a sparse end bin, keeping row order", {
  set.seed(9)
  x <- c(runif(200, 10, 20), 0, 0.1)   # two outliers make bin 1 sparse
  df <- data.frame(id = seq_along(x), x = x, group_x = "mine")
  out <- suppressMessages(trunc_coverage(df, "x", breaks = 5, n_min = 3))
  # one outlier per pass (ceiling(2/2), then ceiling(1/2)): both go, nothing else
  expect_false(any(out$x < 1))
  expect_equal(nrow(out), 200)
  # row order and the user's own columns are kept
  expect_true(!is.unsorted(out$id))
  expect_identical(unique(out$group_x), "mine")
  expect_setequal(names(out), names(df))
})

test_that("the last bin loses ceiling(n/2) rows, not one more", {
  # 3 rows in the last bin: one pass drops 2, leaving 1000 alone in the new last
  # bin (dropping 3 would leave 1:100, whose last bin holds 25)
  df <- data.frame(x = c(1:100, 1000, 1001, 1002))
  counts <- character()
  withCallingHandlers(
    expect_error(trunc_coverage(df, "x", breaks = 4, n_min = 10, max_loops = 1), "max_loops = 1"),
    message = function(m) {
      if (grepl("^Current group counts", conditionMessage(m))) counts <<- c(counts, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
  expect_length(counts, 2)
  expect_match(counts[2], "last\\s+1\\b")
})

test_that("hitting max_loops is an error", {
  df <- data.frame(x = c(1:100, 1e6))
  expect_error(suppressMessages(trunc_coverage(df, "x", breaks = 10, n_min = 5, max_loops = 0)),
               "reached max_loops = 0")
})
