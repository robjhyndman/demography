test_that("plot methods draw without error", {
  pdf(NULL)
  on.exit(dev.off())
  x <- extract.years(fr.mort, 2000:2006)
  expect_no_error({
    plot(x)
    lines(x, years = 2001, col = 2)
    points(x, years = 2002)
    plot(x, plot.type = "time")
    plot(x, transform = FALSE)
    plot(aus.fert)
  })

  lt <- lifetable(x, series = "male")
  expect_no_error({
    plot(lt)
    lines(lt)
  })

  expect_no_error(plot(lca(x, series = "male")))

  fc <- forecast(fdm(extract.years(fr.sm, 1960:2001), series = "male", order = 2), h = 5)
  expect_no_error({
    plot(fc)
    plot(fc, plot.type = "component")
  })

  err <- suppressWarnings(compare.demogdata(extract.years(fr.mort, 2002:2006), fc))
  expect_no_error({
    plot(err)
    plot(err, transform = FALSE)
  })
  expect_match(capture.output(print(err))[1], "Demographic comparison for FRATNP")
})
