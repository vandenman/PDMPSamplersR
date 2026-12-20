test_that("fitted Boomerang rejects incompatible configurations before starting Julia", {
  run <- function(...) brm_pdmp(y ~ x, data.frame(y = 1:4, x = 4:1),
                               boomerang_reference = "laplace", ...)
  expect_error(run(flow = "ZigZag"), "requires Boomerang")
  expect_error(run(flow_mean = 1), "fitted reference")
  expect_error(run(flow_cov = diag(2)), "fitted reference")
  expect_error(run(adaptive_scheme = "diagonal"), "fitted reference")
  expect_error(run(sticky = TRUE), "continuous sampling")
  expect_error(run(subsample_size = 2L, n_anchor_updates = 1L), "fixed subsampling anchor")
  expect_error(brm_pdmp(y ~ x, data.frame(y = 1:4, x = 4:1),
                        boomerang_reference = "bad"), "laplace")
})

test_that("controls leave refresh defaults to the flow", {
  expect_null(sampler_control(grid_n_min = 4L)$adaptive_boomerang_refresh_rate)
  expect_error(sampler_control(adaptive_boomerang_refresh_rate = -1), "nonnegative")
  expect_equal(sampler_control(adaptive_boomerang_refresh_rate = .7)$adaptive_boomerang_refresh_rate, .7)
})

test_that("fitted brms Gaussian moments agree with the conjugate posterior", {
  skip_if_not(identical(Sys.getenv("PDMPSAMPLERSR_SLOW_TESTS"), "true"))
  d <- data.frame(x = c(-1,1,1,-1), y = c(-1,2,1,0))
  fit <- brm_pdmp(y ~ 0 + x, d, family = gaussian(),
    prior = c(brms::set_prior("normal(0,1)",class="b"),
              brms::set_prior("constant(1)",class="sigma")),
    boomerang_reference = "laplace", flow = "Boomerang",
    control = sampler_control(grid_n_min = 4L), T = 4000, seed = 420L,
    discretize_dt = 0.25, n_chains = 2L, show_progress = FALSE)
  x <- as.matrix(fit)[,"b_x"]
  expect_lt(abs(mean(x) - .8), .04)
  expect_lt(abs(var(x) - .2), .04)
  expect_true(all(attr(fit,"pdmp_stats")$initial_refresh_rate == .3))
})

test_that("indexed logit terms require fixed scales and map by Stan name", {
  d <- data.frame(y = rep(0:1, 4), x = 1:8, id = factor(rep(1:4, 2)))
  f <- y ~ 0 + x + (1 | id)
  fam <- brms::bernoulli()
  p <- brms::set_prior("constant(1.5)", class = "sd")
  sd <- brms::standata(f, data = d, family = fam, prior = p)
  code <- brms::stancode(f, data = d, family = fam, prior = p)
  spec <- .fixed_logit_groups(f, fam, sd, code, NULL)
  expect_true(subsampling_eligibility(f, fam, groups = spec)$eligible)
  expect_null(.fixed_logit_groups(f, fam, sd, brms::stancode(f, data = d, family = fam), NULL))
  expect_null(.fixed_logit_groups(f, fam, sd, code, list()))
  unc <- c("b.1", paste0("z_1.1.", 4:1))
  rows <- .indexed_logit_rows(spec, unc, nrow(d))
  expect_equal(as.vector(rows$index), rep(5:2, 2))
  expect_equal(as.vector(rows$value), rep(1.5, 8))
  expect_error(.indexed_logit_rows(spec, unc[-2], nrow(d)), "verify")
  expect_equal(map_can_stick(unc, c("b.x", "z_1.1.3"), c(x = TRUE, z_1.1.3 = TRUE)),
               c(TRUE, FALSE, TRUE, FALSE, FALSE))
})

test_that("the direct ZigZag grid requires a verified Gaussian prior", {
  d <- data.frame(y=rep(0:1,4), x=seq_len(8), id=factor(rep(1:4,2)))
  f <- y ~ 0 + x
  fam <- brms::bernoulli()
  p <- brms::set_prior("normal(-0.2, 1.5)", class="b")
  code <- brms::stancode(f,data=d,family=fam,prior=p)
  expect_true(.affine_brms_prior(code,"b.1",NULL,NULL))
  expect_false(.affine_brms_prior(code,"b.1",NULL,list()))
  expect_false(.affine_brms_prior(code,c("b.1","sigma"),NULL,NULL))
  expect_false(.affine_brms_prior(sub("normal_lpdf","student_t_lpdf",code),"b.1",NULL,NULL))
  expect_false(.affine_brms_prior(paste(code,"target += extra;"),"b.1",NULL,NULL))
  fg <- y ~ 0 + x + (1|id)
  pg <- c(p,brms::set_prior("constant(1)",class="sd"))
  cg <- brms::stancode(fg,data=d,family=fam,prior=pg)
  sd <- brms::standata(fg,data=d,family=fam,prior=pg)
  groups <- .fixed_logit_groups(fg,fam,sd,cg,NULL)
  expect_true(.affine_brms_prior(cg,c("b.1",paste0("z_1.1.",1:4)),groups,NULL))
})
