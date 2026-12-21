# Integration tests that require Julia to be set up.
# These tests are skipped if Julia is not available.

test_that("pdmp_sample runs with a simple normal gradient", {
  skip_on_cran()
  skip_if_no_pdmp_julia_backend()

  d <- 2
  neg_grad <- function(x) x

  result <- pdmp_sample(pdmp_model(d, neg_grad), zigzag(), thinning_strategy(), T = 500, show_progress = FALSE)

  expect_s3_class(result, "pdmp_result")
  expect_equal(result$d, d)
  expect_equal(result$n_chains, 1L)

  samples <- discretize(result)
  expect_true(is.matrix(samples))
  expect_equal(ncol(samples), d)
  expect_gt(nrow(samples), 10)
})

test_that("pdmp_sample with BouncyParticle flow", {
  skip_on_cran()
  skip_if_no_pdmp_julia_backend()

  d <- 3
  neg_grad <- function(x) x

  result <- pdmp_sample(pdmp_model(d, neg_grad), bouncy_particle(), thinning_strategy(), T = 500,
    show_progress = FALSE)

  expect_s3_class(result, "pdmp_result")
  samples <- discretize(result)
  expect_true(is.matrix(samples))
  expect_equal(ncol(samples), d)
})

test_that("pdmp_sample with GridThinningStrategy", {
  skip_on_cran()
  skip_if_no_pdmp_julia_backend()

  d <- 2
  neg_grad <- function(x) x
  neg_hess <- function(x) diag(d)

  result <- pdmp_sample(pdmp_model(d, neg_grad, neg_hess), zigzag(), grid_thinning_strategy(N = 30L), T = 500,
    show_progress = FALSE)

  expect_s3_class(result, "pdmp_result")
  samples <- discretize(result)
  expect_true(is.matrix(samples))
  expect_equal(ncol(samples), d)
})

test_that("pdmp_sample with multiple chains", {
  skip_on_cran()
  skip_if_no_pdmp_julia_backend()

  d <- 2
  neg_grad <- function(x) x

  result <- pdmp_sample(pdmp_model(d, neg_grad), zigzag(), thinning_strategy(), T = 500, n_chains = 2L,
    show_progress = FALSE)

  expect_s3_class(result, "pdmp_result")
  expect_equal(result$n_chains, 2L)

  samples_1 <- discretize(result, chain = 1L)
  samples_2 <- discretize(result, chain = 2L)
  expect_true(is.matrix(samples_1))
  expect_true(is.matrix(samples_2))
  expect_equal(ncol(samples_1), d)
  expect_equal(ncol(samples_2), d)
})

test_that("pdmp_sample posterior mean is reasonable for standard normal", {
  skip_on_cran()
  skip_if_no_pdmp_julia_backend()

  d <- 2
  neg_grad <- function(x) x

  result <- pdmp_sample(pdmp_model(d, neg_grad), zigzag(), thinning_strategy(), T = 5000,
    show_progress = FALSE)

  posterior_means <- mean(result)
  expect_length(posterior_means, d)
  expect_true(all(abs(posterior_means) < 0.5))
})

test_that("pdmp_sample rejects invalid gradient function", {
  expect_error(PDMPSamplersR:::.pdmp_sample_manual("not a function", d = 2, flow = "ZigZag", T = 100), "function")
  expect_error(pdmp_sample(pdmp_model(2, function(x) x[1]), zigzag(), thinning_strategy(), T = 100), "length")
})

test_that("grid bounds default to value_quadratic and reject removed modes", {
  params <- PDMPSamplersR:::validate_pdmp_params(
    d = 2, flow = "ZigZag", algorithm = "GridThinningStrategy", T = 10)
  expect_identical(params$grid_bound, "value_quadratic")
  for (removed in c("flat", "linear", "auto", "shared_node")) {
    expect_error(PDMPSamplersR:::validate_pdmp_params(
      d = 2, flow = "ZigZag", algorithm = "GridThinningStrategy", T = 10,
      grid_bound = removed), "should be one of")
  }
})

test_that("pdmp_sample forwards support-boundary diagnostics", {
  skip_on_cran()
  skip_if_no_pdmp_julia_backend()

  d <- 2
  neg_grad <- function(x) {
    if (x[1] >= 1) stop("Outside support")
    c(-1, 0)
  }
  neg_hess <- function(x) matrix(0, d, d)

  expect_error(
    pdmp_sample(pdmp_model(d, neg_grad, neg_hess), bouncy_particle(), grid_thinning_strategy(N = 30L),
      T = 10, x0 = c(0.999, 0), theta0 = c(1, 0), show_progress = FALSE, materialize = FALSE,
      seed = 42,
      support_boundary = support_boundary_control(
        mode = "line_search",
        max_bisection_steps = 3
      )),
    "SupportBoundaryError|Boundary localized",
    class = "pdmp_support_boundary_error"
  )
})

test_that("pdmp_sample accepts line_search_truncated_refresh for BPS-family flows", {
  skip_on_cran()
  skip_if_no_pdmp_julia_backend()

  d <- 2
  neg_grad <- function(x) {
    if (x[1] >= 1) stop("Outside support")
    c(-1, 0)
  }
  neg_hess <- function(x) matrix(0, d, d)

  result <- pdmp_sample(pdmp_model(d, neg_grad, neg_hess), bouncy_particle(), grid_thinning_strategy(N = 30L),
    T = 5, x0 = c(0.999, 0), theta0 = c(1, 0), show_progress = FALSE, materialize = FALSE,
    seed = 42,
    support_boundary = support_boundary_control(
      mode = "line_search_truncated_refresh",
      max_refresh_attempts = 200,
      refresh_probe_time = 1e-4
    ))

  expect_s3_class(result, "pdmp_result")
  expect_gte(result$stats$support_boundary_events[[1]], 1)
})

# ──────────────────────────────────────────────────────────────────────────────
# Smoke tests for all dynamics (just check they run, not correctness)
# ──────────────────────────────────────────────────────────────────────────────

test_that("pdmp_sample runs with Boomerang flow", {
  skip_on_cran()
  skip_if_no_pdmp_julia_backend()

  d <- 2
  neg_grad <- function(x) x

  result <- pdmp_sample(pdmp_model(d, neg_grad), boomerang(), grid_thinning_strategy(N = 30L), T = 500,
    show_progress = FALSE)

  expect_s3_class(result, "pdmp_result")
  expect_equal(result$d, d)
})

test_that("pdmp_sample runs with AdaptiveBoomerang (diagonal)", {
  skip_on_cran()
  skip_if_no_pdmp_julia_backend()

  d <- 2
  neg_grad <- function(x) x

  result <- pdmp_sample(pdmp_model(d, neg_grad), adaptive_boomerang(scheme = "diagonal"),
    grid_thinning_strategy(N = 30L), T = 5000, show_progress = FALSE)

  expect_s3_class(result, "pdmp_result")
  expect_equal(result$d, d)
})

test_that("pdmp_sample runs with AdaptiveBoomerang (fullrank)", {
  skip_on_cran()
  skip_if_no_pdmp_julia_backend()

  d <- 2
  neg_grad <- function(x) x

  result <- pdmp_sample(pdmp_model(d, neg_grad), adaptive_boomerang(scheme = "fullrank"),
    grid_thinning_strategy(N = 30L), T = 5000, show_progress = FALSE)

  expect_s3_class(result, "pdmp_result")
  expect_equal(result$d, d)
})

test_that("pdmp_sample runs with PreconditionedZigZag", {
  skip_on_cran()
  skip_if_no_pdmp_julia_backend()

  d <- 2
  neg_grad <- function(x) x

  result <- pdmp_sample(pdmp_model(d, neg_grad), preconditioned_zigzag(), grid_thinning_strategy(N = 30L),
    T = 500, show_progress = FALSE)

  expect_s3_class(result, "pdmp_result")
  expect_equal(result$d, d)
})

test_that("pdmp_sample runs with PreconditionedBPS", {
  skip_on_cran()
  skip_if_no_pdmp_julia_backend()

  d <- 2
  neg_grad <- function(x) x

  result <- pdmp_sample(pdmp_model(d, neg_grad), preconditioned_bps(), grid_thinning_strategy(N = 30L),
    T = 500, show_progress = FALSE)

  expect_s3_class(result, "pdmp_result")
  expect_equal(result$d, d)
})

test_that("custom gradients preserve explicit velocity and BPS refresh rate", {
  skip_on_cran()
  skip_if_no_pdmp_julia_backend()
  velocity <- c(0.25, -0.75)
  fit <- pdmp_sample(pdmp_model(2, function(x) x), bouncy_particle(refresh_rate = 0.7),
    grid_thinning_strategy(N = 30L), x0 = c(1, 2), theta0 = velocity, T = 0.1, seed = 44L,
    show_progress = FALSE)
  expect_equal(fit$initial_states[[1]]$position, c(1, 2))
  expect_equal(fit$initial_states[[1]]$physical_velocity, velocity)
  expect_equal(fit$stats$initial_refresh_rate, 0.7)
})
