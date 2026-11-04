test_that("estimators pool chains by run length, as in PDMPSamplers.jl", {
  skip_if_no_pdmp_julia_backend()

  neg_gradient <- function(x) x - c(1, -1)
  result <- pdmp_sample(neg_gradient, d = 2, flow = "ZigZag",
                        algorithm = "GridThinningStrategy", T = 2000,
                        n_chains = 2L, seed = 1L, show_progress = FALSE)

  # Both main runs last T, so each chain gets weight 1/2.
  m1 <- mean(result, chain = 1)
  m2 <- mean(result, chain = 2)
  m <- mean(result)
  expect_equal(m, (m1 + m2) / 2, tolerance = 1e-10)

  # within-chain variance plus the spread of the chain means
  v1 <- var(result, chain = 1)
  v2 <- var(result, chain = 2)
  expect_equal(var(result), (v1 + (m1 - m)^2 + v2 + (m2 - m)^2) / 2, tolerance = 1e-10)
  expect_equal(sd(result), sqrt(var(result)))
  expect_equal(diag(cov(result)), var(result), tolerance = 1e-10)
  expect_equal(unname(diag(cor(result))), c(1, 1), tolerance = 1e-10)

  # quantiles of the pooled distribution
  q <- quantile(result, probs = c(0.2, 0.8), coordinate = 1L)
  expect_equal(cdf(result, q[1], coordinate = 1L), 0.2, tolerance = 1e-6)
  expect_equal(cdf(result, q[2], coordinate = 1L), 0.8, tolerance = 1e-6)
  expect_equal(median(result, coordinate = 1L),
               quantile(result, probs = 0.5, coordinate = 1L))

  expect_equal(ess(result), ess(result, chain = 1) + ess(result, chain = 2))

  # a discretization is a single path
  expect_error(discretize(result), "chain")
  expect_equal(nrow(discretize(result, chain = 2, dt = 1)), 2001L)
})

test_that("T is the length of the main run, after the warmup", {
  skip_if_no_pdmp_julia_backend()

  neg_gradient <- function(x) x
  result <- pdmp_sample(neg_gradient, d = 1, flow = "ZigZag",
                        algorithm = "GridThinningStrategy", T = 1000,
                        t_warmup = 500, seed = 1L, show_progress = FALSE)
  expect_equal(nrow(discretize(result, dt = 1)), 1001L)
})
