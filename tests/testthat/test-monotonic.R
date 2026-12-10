test_that("cm.spline() and cm.splinefun() interpolate monotonic data monotonically", {
  x <- 1:5
  y <- c(1, 2, 2, 4, 10)
  s <- cm.spline(x, y, n = 50)
  expect_length(s$x, 50)
  expect_equal(range(s$x), c(1, 5))
  expect_true(all(diff(s$y) >= 0))
  expect_equal(s$y[c(1, 50)], c(1, 10))

  f <- cm.splinefun(x, y)
  expect_equal(f(x), y)
  expect_true(all(diff(f(seq(1, 5, length.out = 200))) >= 0))
  expect_equal(f(seq(1, 5, length.out = 50)), s$y)
})
