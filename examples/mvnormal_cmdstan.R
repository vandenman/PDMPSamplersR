# renv::install(".", prompt = FALSE)
library(PDMPSamplersR)
library(tibble)
library(ggplot2)
library(patchwork)
library(fs)

theme_set(
  theme_bw(base_size = 32) +
    theme(geom = element_geom(pointshape = 21, pointsize = 15, fill = scales::alpha("grey", .5)))
)

stan_model_dir <- system.file("stan", "models", package = "PDMPSamplersR")

set.seed(123)
d <- 5
mean_vec <- rnorm(d, 0, 2)
cov_matrix <- stats::rWishart(1, df = d + 2, Sigma = diag(d))[, , 1]
stan_data <- list(N = 5, mu = mean_vec, sigma = cov_matrix)


model_path <- path(stan_model_dir, "mvnormal.stan")
result <- pdmp_sample(pdmp_model(model_path, stan_data), zigzag(mean = mean_vec, cov = cov_matrix),
                      thinning_strategy(), T = 10000)

result
cov(result) - cov_matrix
mean(result) - mean_vec

est_mean <- mean(result)
est_cov  <- cov(result)

tib <- tibble(
  truth       = c(mean_vec, cov_matrix[lower.tri(cov_matrix, diag = TRUE)]),
  estimate_zz = c(est_mean, est_cov[lower.tri(est_cov, diag = TRUE)]),
  parameter   = c(paste0("mu[", 1:d, "]"), unlist(lapply(1:d, function(i) paste0("sigma[", i:d, ", ", i, "]")))),
  what        = rep(c("mu", "sigma"), times = c(d, d * (d + 1) / 2))
)

ggplot(tib, aes(x = truth, y = estimate_zz)) +
  geom_abline(slope = 1, intercept = 0, color = "grey", alpha = .8) +
  geom_point(shape = 21, size = 12, fill = "grey", alpha = .65) +
  facet_wrap(~what, scales = "free") +
  theme_bw(base_size = 30) +
  labs(title = "ZigZag PDMP", x = "True value", y = "Estimated value")

result2 <- pdmp_sample(pdmp_model(model_path, stan_data), zigzag(),
                       grid_thinning_strategy(N = 30L), T = 10000)
result2
cov(result2) - cov_matrix
mean(result2) - mean_vec

est_mean <- mean(result2)
est_cov  <- cov(result2)

tib <- tibble(
  truth       = c(mean_vec, cov_matrix[lower.tri(cov_matrix, diag = TRUE)]),
  estimate_zz = c(est_mean, est_cov[lower.tri(est_cov, diag = TRUE)]),
  parameter   = c(paste0("mu[", 1:d, "]"), unlist(lapply(1:d, function(i) paste0("sigma[", i:d, ", ", i, "]")))),
  what        = rep(c("mu", "sigma"), times = c(d, d * (d + 1) / 2))
)

ggplot(tib, aes(x = truth, y = estimate_zz)) +
  geom_abline(slope = 1, intercept = 0, color = "grey", alpha = .8) +
  geom_point(shape = 21, size = 12, fill = "grey", alpha = .65) +
  facet_wrap(~what, scales = "free") +
  theme_bw(base_size = 30) +
  labs(title = "ZigZag PDMP", x = "True value", y = "Estimated value")


set.seed(123)
d <- 12
mean_vec <- rep(0, d)
cov_matrix <- stats::rWishart(1, df = d + 2, Sigma = diag(d))[, , 1]
cov_matrix <- diag(diag(cov_matrix))
stan_data <- list(N = d, mu = mean_vec, sigma = cov_matrix)



prior_incl_prob <- seq(0.1, 0.9, length.out = d)
alg <- sticky(grid_thinning_strategy(N = 30L), model_prior = bernoulli(prior_incl_prob),
              slab_density_at_zero = dnorm(rep(0, d), mean_vec, sqrt(diag(cov_matrix))))
result3 <- pdmp_sample(pdmp_model(model_path, stan_data), zigzag(), alg, T = 10000)

tib <- tibble(true = prior_incl_prob, est  = inclusion_probs(result3))
ggplot(tib, aes(x = true, y = est)) +
  geom_abline(slope = 1, intercept = 0, color = "grey", alpha = .8) +
  geom_point() +
  labs(title = "ZigZag PDMP with variable selection", x = "True inclusion probability", y = "Estimated inclusion probability")



# BIASED! needs a function because the conditionals change!
set.seed(123)
d <- 12
mean_vec <- rep(0, d)
cov_matrix <- stats::rWishart(1, df = d + 2, Sigma = diag(d))[, , 1]
stan_data <- list(N = d, mu = mean_vec, sigma = cov_matrix)

prior_incl_prob <- seq(0.1, 0.9, length.out = d)


alg <- aggregate_sticky(grid_thinning_strategy(N = 30L), bernoulli(prior_incl_prob),
                        dense_gaussian_slab(mean_vec, cov_matrix, coef = "x"))
result4 <- pdmp_sample(pdmp_model(model_path, stan_data), zigzag(), alg, T = 10000)

tib <- tibble(true = prior_incl_prob, est  = inclusion_probs(result4))
ggplot(tib, aes(x = true, y = est)) +
  geom_abline(slope = 1, intercept = 0, color = "grey", alpha = .8) +
  geom_point() +
  labs(title = "ZigZag PDMP with variable selection", x = "True inclusion probability", y = "Estimated inclusion probability")

# results are biased because covariance matrix is not diagonal

# different model prior: beta-binomial
set.seed(123)
d <- 7
mean_vec <- rep(0, d)
cov_matrix <- stats::rWishart(1, df = d + 2, Sigma = diag(d))[, , 1]
cov_matrix <- diag(diag(cov_matrix))
stan_data <- list(N = d, mu = mean_vec, sigma = cov_matrix)

model_prior = betabernoulli(1, 1)
prior_incl_prob <- extraDistr::dbbinom(0:d, size = 1, alpha = model_prior$a, beta = model_prior$b)
beta_binomial_pmf <- function(k, d, a, b, log = FALSE, individual_model = FALSE) {
  # Inputs:
  # - k: number of ones (successes)
  # - d: total number of trials (length of binary vector)
  # - a, b: Beta prior parameters

  # Log binomial coefficient: log(C(d, k)) = lfactorial(d) - lfactorial(k) - lfactorial(d - k)
  log_binomial_coeff <- lfactorial(d) - lfactorial(k) - lfactorial(d - k)

  # Log Beta function terms: log(B(a+k, b+d-k)) and log(B(a, b))
  log_beta_numerator <- lbeta(a + k, b + d - k)
  log_beta_denominator <- lbeta(a, b)

  # Combine in log space and exponentiate
  log_prob <- (!individual_model) * log_binomial_coeff + log_beta_numerator - log_beta_denominator
  if (log) {
     return(log_prob)
  }
  exp(log_prob)
}
# beta_binomial_pmf(0:d, d, model_prior$a, model_prior$b)
prior_incl_prob <- rep(model_prior$a / (model_prior$a + model_prior$b), d)


alg <- sticky(grid_thinning_strategy(N = 30L), model_prior = model_prior,
              slab_density_at_zero = dnorm(rep(0, d), mean_vec, sqrt(diag(cov_matrix))))
result5 <- pdmp_sample(pdmp_model(model_path, stan_data), zigzag(), alg, T = 10000)

tib_incl <- tibble(true = prior_incl_prob, est  = inclusion_probs(result5))
plt_incl <- ggplot(tib_incl, aes(x = true, y = est)) +
  geom_abline(slope = 1, intercept = 0, color = "grey", alpha = .8) +
  geom_point() +
  labs(title = "Inclusion probabilities", x = "True inclusion probability", y = "Estimated inclusion probability")

model_frequencies <- table(apply(1L * (discretize(result5) != 0), 1L, paste0, collapse = ""))
model_probabilities <- model_frequencies / sum(model_frequencies)

# the no. 1s in the models
model_sizes <- nchar(gsub("0", "", names(model_frequencies), fixed = TRUE))

all_model_probabilities <- beta_binomial_pmf(0:d, d, model_prior$a, model_prior$b, log = TRUE, individual_model = TRUE)
expected_model_probabilities <- all_model_probabilities[model_sizes + 1]

tib_model <- tibble(
  true_log_model_probs = expected_model_probabilities,
  est_log_model_probs  = log(unname(c(model_probabilities))),
)
plt_model <- ggplot(tib_model, aes(x = true_log_model_probs, y = est_log_model_probs)) +
  geom_abline(slope = 1, intercept = 0, color = "grey", alpha = .8) +
  geom_point() +
  labs(title = "Model probabilities", x = "True model probability", y = "Estimated model probability")

plt_incl + plt_model



set.seed(123)
n <- 200
d <- 10
d_on <- floor(0.2 * d)
idx_on <- sample(1:d, d_on, FALSE)
intercept <- -3
beta <- rep(0, d)
beta[idx_on] <- rnorm(d_on, 0, 2)
X <- matrix(rnorm(n * d), n, d)
X <- scale(X)
linpred <- intercept + X %*% beta
y <- c(runif(n, 0, 1) <= plogis(linpred))
fit <- stats::glm(y ~ X, family = binomial())
coef(fit)
cor(coef(fit), c(intercept, beta))
sqrt(mean((coef(fit) - c(intercept, beta))^2))

stan_data <- list(N = n, D = d, X = X, y = y, sd_prior = .1)
model_path <- path(stan_model_dir, "logistic_regression.stan")

alg <- sticky(grid_thinning_strategy(N = 30L), c(Inf, rep(dnorm(0), d)))
result_lr <- pdmp_sample(pdmp_model(model_path, stan_data), zigzag(), alg, T = 10000)

tib_lr <- tibble(
  true   = rep(c(intercept, beta), 2),
  est    = c(mean(result_lr), coef(fit)),
  how    = rep(c("Bayes", "Frequentist"), each = d + 1),
  p_incl = c(inclusion_probs(result_lr), rep(1, d+1)),
  param  = rep(c("intercept", rep("beta", d)), 2)
)
plt_recovery <- ggplot(tib_lr, aes(x = true, y = est, fill = how, shape = param)) +
  geom_abline(slope = 1, intercept = 0, color = "grey", alpha = .8) +
  geom_point(alpha = .5) +
  scale_shape_manual(values = c(21, 24)) +
  facet_wrap(~how) +
  labs(title = "Parameter recovery", x = "True parameter value", y = "Estimated parameter value")

plt_incl_vs_value <- subset(tib_lr, how == "Bayes" & param == "beta") |>
  ggplot(aes(x = est, y = p_incl)) +
  geom_point() +
  labs(title = "Inclusion probability vs. effect size", x = "Estimated posterior mean", y = "Inclusion probability")

plt_recovery / plt_incl_vs_value

# fs::file_delete("stan/models/logistic_regression_model.so")
sd_prior <- 10
stan_data <- list(N = n, D = d, X = X, y = y, sd_prior = sd_prior)

alg <- sticky(grid_thinning_strategy(N = 30L), c(Inf, rep(dnorm(0, 0, sd_prior), d)))
result_lr_sd10 <- pdmp_sample(pdmp_model(model_path, stan_data), zigzag(), alg, T = 20000)

# lib = "stan/models/logistic_regression_model.so"
# JuliaCall::julia_eval(sprintf("begin
# import Libdl
# Libdl.dlclose(%s)
# end", lib))

tib_lr <- tibble(
  true   = rep(c(intercept, beta), 2),
  est    = c(mean(result_lr_sd10), coef(fit)),
  how    = rep(c("Bayes", "Frequentist"), each = d + 1),
  p_incl = c(inclusion_probs(result_lr_sd10), rep(1, d+1)),
  param  = rep(c("intercept", rep("beta", d)), 2)
)
plt_recovery <- ggplot(tib_lr, aes(x = true, y = est, fill = how, shape = param)) +
  geom_abline(slope = 1, intercept = 0, color = "grey", alpha = .8) +
  geom_point(alpha = .5) +
  scale_shape_manual(values = c(21, 24)) +
  facet_wrap(~how) +
  labs(title = "Parameter recovery", x = "True parameter value", y = "Estimated parameter value")

plt_incl_vs_value <- subset(tib_lr, how == "Bayes" & param == "beta") |>
  ggplot(aes(x = est, y = p_incl)) +
  geom_point() +
  labs(title = "Inclusion probability vs. effect size", x = "Estimated posterior mean", y = "Inclusion probability")

plt_recovery / plt_incl_vs_value


# t-test
library(PDMPSamplersR)
set.seed(123)
nx <- 30
ny <- 35
mux <- 0
muy <- 0.5
sigma2 <- 2.1

x1 <- rnorm(nx, mux, sqrt(sigma2))
x2 <- rnorm(ny, muy, sqrt(sigma2))

rscale <- 1.0
analytic_results <- BayesFactor::ttestBF(x = x1, y = x2, rscale = rscale)

stan_data <- list(nx = nx, ny = ny, x = x1, y = x2, rscale = rscale)
model_path <- path(stan_model_dir, "ttest.stan")

# ignore this for now
alg <- sticky(grid_thinning_strategy(N = 30L), c(Inf, dcauchy(0, 0, rscale), Inf))
result_ttest <- pdmp_sample(pdmp_model(model_path, stan_data), zigzag(), alg, T = 100000)

prior_inclusion_prob <- 0.5
posterior_inclusion_prob <- inclusion_probs(result_ttest)[2]
prior_odds <- prior_inclusion_prob / (1 - prior_inclusion_prob)
posterior_odds <- posterior_inclusion_prob / (1 - posterior_inclusion_prob)
bayes_factor_10 <- posterior_odds / prior_odds

# Finite-time PDMP estimates only approximate the analytic Bayes factor here.
c(
  pdmp_bf = bayes_factor_10,
  analytic_bf = BayesFactor::extractBF(analytic_results, onlybf = TRUE)
)

# BridgeStan does not expose this comparison automatically in this example.
# mean(exp(result_ttest$samples[, 3]))
