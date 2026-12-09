test_that("cohort lifetables report their years", {
  lt <- lifetable(fr.mort, type = "cohort", ages = 0, years = 1900:1902)
  df <- expect_no_warning(as.data.frame(lt))
  expect_equal(unique(df$year), 1900:1902)

  lt <- lifetable(fr.mort, type = "cohort", ages = 60:62, years = 1950)
  df <- expect_no_warning(as.data.frame(lt))
  expect_equal(unique(df$year), 1950)
  expect_equal(df$x[!duplicated(df$x)][1], 60)
})
