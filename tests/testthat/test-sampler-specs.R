test_that("sampler specifications are validated R objects", {
  model <- pdmp_model(2, function(x) x, function(x) diag(2))
  expect_s3_class(model, "pdmp_model")
  expect_s3_class(zigzag(), "pdmp_flow")
  expect_s3_class(grid_thinning_strategy(), "pdmp_algorithm")
  algorithm <- sticky(grid_thinning_strategy(N = 9L, N_min = 4L), c(0.5, Inf))
  expect_s3_class(algorithm, "pdmp_sticky_algorithm")
  expect_identical(unserialize(serialize(algorithm, NULL)), algorithm)
  expect_error(pdmp_model(0, identity), "positive")
  expect_error(pdmp_model(2, 1), "function")
  expect_error(zigzag(2, mean = 0), "length")
  expect_error(boomerang(cov = matrix(c(1, 2, 2, 1), 2)), "positive-definite")
  expect_error(adaptive_boomerang(scheme = "diagonal", cov = matrix(c(1,.1,.1,1),2)), "diagonal")
  expect_error(grid_thinning_strategy(N = 3, N_min = 4), "exceed")
  expect_error(sticky(grid_thinning_strategy(), c(-1, Inf)), "nonnegative")
  expect_error(sticky(grid_thinning_strategy(), c(1, Inf), c(TRUE, TRUE)), "non-stickable")
  expect_error(sticky(grid_thinning_strategy(), 1, model_prior = bernoulli()), "either")
  expect_error(sticky(algorithm, 1), "non-sticky")
  expect_error(aggregate_sticky(thinning_strategy(), bernoulli(), dense_gaussian_slab(0, matrix(1))), "grid")
  expect_error(brms_subsampling(2, use_anchor_bank = TRUE), "anchor updates")
})

test_that("pdmp_model dispatches on dimensions and Stan paths", {
  hessian <- function(x) diag(2)
  manual <- pdmp_model(2L, identity, hessian)
  expect_identical(manual, pdmp_model(2, identity, hessian))
  expect_identical(manual, pdmp_model(x = 2L, neg_gradient = identity, hessian = hessian))
  expect_error(pdmp_model(list()), "numeric model dimension or a character path")

  stan_file <- tempfile(fileext = ".stan")
  data_file <- tempfile(fileext = ".json")
  file.create(stan_file, data_file)
  on.exit(unlink(c(stan_file, data_file)), add = TRUE)
  data <- list(N = 2L, mu = c(0, 0), sigma = diag(2))
  compile <- stan_compile_options(cache = TRUE, cache_dir = tempfile())
  model <- pdmp_model(stan_file, data, compile_options = compile)
  expect_s3_class(model, "stan_pdmp_model")
  expect_identical(model, pdmp_model(x = stan_file, standata = data,
                                    compile_options = compile))
  expect_identical(model, unserialize(serialize(model, NULL)))
  expect_identical(pdmp_model(stan_file, data_file)$standata, normalizePath(data_file))
  subsampling <- stan_subsampling(2L, 1L, data, stan_residual_envelope(c(1, 1)))
  subsampled <- pdmp_model(stan_file, data, subsampling = subsampling)
  expect_identical(subsampled$subsampling, subsampling)
  expect_true(stan_subsampling(2L, 1L, data, stan_residual_envelope(c(1, 1)),
                               require_no_main_full_data = TRUE)$settings$subsampling_require_no_main_full_data)
  expect_identical(subsampled, pdmp_model(x = stan_file, standata = data, subsampling = subsampling))
  expect_error(pdmp_model(stan_file, 2), "data list or JSON path")
})

test_that("objects normalize without overwriting legacy settings", {
  algorithm <- sticky(grid_thinning_strategy(N = 12L, N_min = 4L, bound = "constant"), c(0.4, Inf))
  settings <- PDMPSamplersR:::.resolve_sampler_specs(
    adaptive_boomerang(2, scheme = "fullrank"), algorithm,
    sampler_control(), character(), "manual")
  expect_identical(settings$flow, "AdaptiveBoomerang")
  expect_identical(settings$control$object_adaptive_scheme, "fullrank")
  expect_identical(settings$grid_n, 12L)
  expect_identical(settings$control$grid_n_min, 4L)
  expect_identical(settings$release_rates, c(0.4, Inf))
  expect_null(settings$model_prior)
  expect_error(PDMPSamplersR:::.resolve_sampler_specs(zigzag(), algorithm,
    sampler_control(), "grid_n", "manual"), "belong inside")
  model <- pdmp_model(2, identity)
  expect_error(pdmp_sample(model, zigzag(), algorithm, grid_n = 3L), "unused argument|must be (used|empty)")
  expect_error(pdmp_sample(model, zigzag(), algorithm, sticky = TRUE), "unused argument|must be (used|empty)")
  expect_error(pdmp_sample(model, zigzag(3), algorithm), "dimension")
  expect_error(pdmp_sample(model, "ZigZag", algorithm), "flow constructor")
  expect_error(pdmp_sample(model, zigzag(), "GridThinningStrategy"), "algorithm constructor")
  expect_error(pdmp_sample(identity, d = 2L), "pdmp_model")
  expect_error(brm_pdmp(y ~ x, data.frame(y=1:2, x=1:2), flow="ZigZag"), "flow constructor")
  expect_error(brm_pdmp(y ~ x, data.frame(y=1:2, x=1:2), grid_n=10L), "specifications")
  expect_error(brm_pdmp(y ~ x, data.frame(y=1:2, x=1:2), subsample_size=1L), "specifications")
  expect_false("pdmp_sample_from_stanmodel" %in% getNamespaceExports("PDMPSamplersR"))
})

test_that("direct rates and prior-based specifications resolve masks correctly", {
  validate <- PDMPSamplersR:::validate_pdmp_params
  p <- validate(2, "ZigZag", "GridThinningStrategy", 10, sticky = TRUE,
                release_rates = c(0.2, Inf))
  expect_identical(p$can_stick, c(TRUE, FALSE))
  expect_identical(p$release_rates, c(0.2, Inf))
  expect_error(validate(2, "ZigZag", "GridThinningStrategy", 10, sticky = TRUE,
                        release_rates = 0.2), "length")
  expect_error(validate(2, "ZigZag", "GridThinningStrategy", 10, sticky = TRUE,
                        release_rates = c(0.2, Inf), can_stick = c(TRUE, TRUE)), "non-stickable")
  p <- validate(2, "ZigZag", "GridThinningStrategy", 10, sticky = TRUE,
                model_prior = bernoulli(c(.5, 1)), parameter_prior = 0.4,
                infer_sticky_mask = TRUE)
  expect_identical(p$can_stick, c(TRUE, FALSE))
  expect_identical(p$parameter_prior, c(.4, .4))
  legacy <- validate(2, "ZigZag", "GridThinningStrategy", 10, sticky = TRUE,
                     model_prior = bernoulli(.5), parameter_prior = c(.4, .4))
  expect_identical(legacy$can_stick, c(FALSE, FALSE))
})

test_that("brms maps direct rates without treating them as prior densities", {
  names <- c("b.x1", "b.x2", "log_sigma")
  out <- PDMPSamplersR:::validate_brms_sticky(TRUE, NULL, NULL, NULL,
    d = 3L, unc_names = names, prior = NULL, subsampled = FALSE,
    release_rates = c(.4, Inf))
  expect_identical(out$can_stick, c(TRUE, FALSE, FALSE))
  expect_identical(out$release_rates, c(.4, Inf, Inf))
  expect_null(out$parameter_prior)
  expect_null(out$model_prior)
  explicit <- PDMPSamplersR:::validate_brms_sticky(TRUE, c(TRUE,FALSE,FALSE), NULL, NULL,
    d = 3L, unc_names = names, prior = NULL, subsampled = FALSE,
    release_rates = c(.4, Inf, Inf), infer_sticky_mask = TRUE)
  expect_identical(explicit$can_stick, c(TRUE,FALSE,FALSE))
  expect_error(PDMPSamplersR:::validate_brms_sticky(TRUE, c(TRUE,FALSE,TRUE), NULL, NULL,
    d = 3L, unc_names = names, prior = NULL, subsampled = FALSE,
    release_rates = rep(.4,3), infer_sticky_mask = TRUE), "unsupported")
})

test_that("object specifications preserve the bridge target and seed", {
  skip_on_cran()
  skip_if_no_pdmp_julia_backend()
  grad <- identity
  hess <- function(x) diag(2)
  model <- pdmp_model(2, grad, hess)
  rate <- 0.4
  bridge <- PDMPSamplersR:::.pdmp_sample_manual(f = grad, d = 2, hessian = hess,
    x0 = c(.1,.2), theta0 = c(1,-1),
    flow = "ZigZag", algorithm = "GridThinningStrategy", grid_n = 20L,
    sticky = TRUE, can_stick = c(TRUE,FALSE), model_prior = bernoulli(.5),
    parameter_prior = rep(rate,2), T = 30, seed = 42, show_progress = FALSE)
  object <- pdmp_sample(model, zigzag(2), sticky(grid_thinning_strategy(), c(rate,Inf)),
    x0 = c(.1,.2), theta0 = c(1,-1), T = 30, seed = 42, show_progress = FALSE)
  prior <- pdmp_sample(model = model, flow = zigzag(),
    algorithm = sticky(grid_thinning_strategy(), model_prior = bernoulli(c(.5,1)), slab_density_at_zero = rate),
    x0 = c(.1,.2), theta0 = c(1,-1), T = 30, seed = 42, show_progress = FALSE)
  expect_equal(discretize(object, dt = .5), discretize(bridge, dt = .5), tolerance = 1e-10)
  expect_equal(discretize(prior, dt = .5), discretize(object, dt = .5), tolerance = 1e-10)
  expect_equal(inclusion_probs(object)[2], 1)
})

test_that("object-based aggregate sticky sampling resolves dependent slabs", {
  skip_on_cran()
  skip_if_no_pdmp_julia_backend()
  cov <- matrix(c(1,.3,.3,1),2)
  precision <- solve(cov)
  model <- pdmp_model(2, function(x) drop(precision %*% x), function(x) precision)
  alg <- aggregate_sticky(grid_thinning_strategy(), bernoulli(c(.5, 1)),
                         dense_gaussian_slab(c(0,0), cov, coef = 1:2))
  result <- pdmp_sample(model, zigzag(), alg, x0 = c(.1,.2), T = 20, seed = 123,
                        show_progress = FALSE)
  expect_s3_class(result, "pdmp_result")
  expect_length(inclusion_probs(result), 2)
  expect_equal(inclusion_probs(result)[2], 1)
})

test_that("Stan models use the same object-based sampler with explicit rates", {
  skip_on_cran()
  skip_if_no_pdmp_julia_backend()
  file <- system.file("stan", "models", "mvnormal.stan", package = "PDMPSamplersR")
  skip_if(!nzchar(file))
  model <- pdmp_model(file, list(N = 2L, mu = c(0,0), sigma = diag(2)),
    compile_options = stan_compile_options(cache = TRUE, cache_dir = tempfile()))
  result <- pdmp_sample(model, zigzag(2), sticky(grid_thinning_strategy(), c(.4, Inf)),
                        T = 20, seed = 42, show_progress = FALSE)
  expect_s3_class(result, "pdmp_result")
  expect_equal(inclusion_probs(result)[2], 1)
})

test_that("brms accepts flow, sticky and subsampling specifications", {
  skip_on_cran()
  skip_if_no_brms_setup()
  data <- data.frame(x = seq(-1,1,length.out = 15), y = rep(c(0,1,1),5))
  result <- brm_pdmp(y ~ 0 + x, data = data, family = brms::bernoulli(),
    prior = brms::prior(normal(0,1), class = "b"), flow = bouncy_particle(refresh_rate = .7),
    algorithm = sticky(grid_thinning_strategy(), kappa = .4),
    subsampling = brms_subsampling(3L),
    T = 15, seed = 42, show_progress = FALSE)
  expect_s3_class(result, "brmsfit")
  expect_true(isTRUE(attr(result, "subsampling")))
})


test_that("full-data brms also accepts a prior-based sticky object", {
  skip_on_cran()
  skip_if_no_brms_setup()
  dat <- data.frame(x = seq(-1,1,length.out = 15), y = rep(c(0,1,1),5))
  fit <- brm_pdmp(y ~ 0 + x, data = dat, family = brms::bernoulli(),
    prior = brms::prior(normal(0,1), class = "b"), flow = zigzag(),
    algorithm = sticky(grid_thinning_strategy(), model_prior = bernoulli(.5)),
    T = 15, seed = 42, show_progress = FALSE)
  expect_s3_class(fit, "brmsfit")
  expect_false(isTRUE(attr(fit, "subsampling")))
})
