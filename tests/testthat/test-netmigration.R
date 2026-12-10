test_that("netmigration() balances the population accounts", {
  mort <- extract.years(set.upperage(nor.mort, 100), 2015:2024)
  pop <- extract.years(set.upperage(nor.pop, 100), 2015:2025)
  fert <- extract.years(nor.fert, 2015:2024)
  mig <- netmigration(mort, fert, pop)
  expect_s3_class(mig, "demogdata")
  expect_equal(mig$type, "migration")
  expect_equal(mig$year, 2015:2024)
  expect_equal(mig$age, 0:100)
  expect_equal(mig$rate$total, mig$rate$male + mig$rate$female)
  expect_equal(mig$pop$total, mig$pop$male + mig$pop$female)

  # Without migration, next year's population at ages 1-99 would be this
  # year's one year younger, less deaths
  p <- length(mig$age)
  nsr <- 1 - lifetable(mort, "female", max.age = 100)$rx
  survivors <- pop$pop$female[1:(p - 2), 1] * (1 - nsr[2:(p - 1), 1])
  expect_equal(
    unname(mig$rate$female[2:(p - 1), 1]),
    unname(pop$pop$female[2:(p - 1), 2] - survivors)
  )
  # Norway has net immigration
  expect_true(all(colSums(mig$rate$total) > 0))

  expect_error(netmigration(fert, mort), "mort not mortality")
  expect_error(netmigration(mort, mort), "fert not fertility")
  expect_error(netmigration(mort, list()), "not demogdata")
})
