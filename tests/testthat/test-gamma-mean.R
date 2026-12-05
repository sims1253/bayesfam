test_that("test-custom-gamma", {
  skip("Nothing custom to test here currently! (May change in future)")
})

test_that("dgamma_mean and rgamma_mean reject a vector mu or a with any element at or below 0", {
  expect_error(dgamma_mean(1, c(-1, 2), 2), "mu > 0")
  expect_error(dgamma_mean(1, c(-1, -2), 2), "mu > 0")
  expect_error(dgamma_mean(1, 1, c(-1, 2)), "a > 0")
  expect_error(dgamma_mean(1, 1, c(-1, -2)), "a > 0")
  expect_error(rgamma_mean(2, c(-1, 2), 2), "mu > 0")
  expect_error(rgamma_mean(2, c(-1, -2), 2), "mu > 0")
  expect_error(rgamma_mean(2, 1, c(-1, 2)), "a > 0")
  expect_error(rgamma_mean(2, 1, c(-1, -2)), "a > 0")
})
