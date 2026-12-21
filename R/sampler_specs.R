# Declarative sampler specifications. These are ordinary R objects and are
# resolved to fresh Julia objects on each sampling call, including after reload.

#' Specify a PDMP target
#'
#' @md
#' @param x Number of unconstrained coordinates, or path to Stan source or a
#'   compiled Stan model.
#' @param neg_gradient Function returning the negative gradient of the log density.
#' @param hessian Optional function returning its Hessian.
#' @return An R model specification, usable with [pdmp_sample()].
#' @details A numeric dimension dispatches to a model defined by R functions;
#'   a character path dispatches to a Stan model.
#' @export
pdmp_model <- function(x, ...) {
  UseMethod("pdmp_model")
}

#' @export
pdmp_model.default <- function(x, ...) {
  cli::cli_abort("Supply a numeric model dimension or a character path to a Stan model.")
}

#' @rdname pdmp_model
#' @export
pdmp_model.numeric <- function(x, neg_gradient, hessian = NULL, ...) {
  rlang::check_dots_empty()
  d <- cast_integer(x, n = 1)
  validate_type(d, type = "integer", n = 1, positive = TRUE)
  if (!is.function(neg_gradient)) cli::cli_abort("{.arg neg_gradient} must be a function.")
  if (!is.null(hessian) && !is.function(hessian)) cli::cli_abort("{.arg hessian} must be a function or NULL.")
  structure(list(d = d, neg_gradient = neg_gradient, hessian = hessian), class = "pdmp_model")
}

#' @param standata Stan data list or JSON path.
#' @param subsampling Optional specification from [stan_subsampling()].
#' @param compile_options Settings from [stan_compile_options()].
#' @param ... Arguments forwarded to the model-specific method, including
#'   the negative gradient and Hessian, or the Stan data and subsampling specification.
#' @md
#' @rdname pdmp_model
#' @export
pdmp_model.character <- function(x, standata, subsampling = NULL,
                                compile_options = stan_compile_options(), ...) {
  rlang::check_dots_empty()
  path_to_stanmodel <- x
  validate_type(path_to_stanmodel, "character", n = 1)
  if (!file.exists(path_to_stanmodel)) cli::cli_abort("Stan model file not found: {.file {path_to_stanmodel}}.")
  if (!grepl("\\.(stan|so|dll|dylib)$", path_to_stanmodel))
    cli::cli_abort("{.arg path_to_stanmodel} must point to Stan source or a compiled Stan library.")
  path_to_stanmodel <- normalizePath(path_to_stanmodel, mustWork = TRUE)
  if (is.character(standata)) {
    validate_type(standata, "character", n = 1)
    if (!file.exists(standata)) cli::cli_abort("Stan data file not found: {.file {standata}}.")
    if (!grepl("\\.json$", standata)) cli::cli_abort("{.arg standata} must be a JSON data file.")
    standata <- normalizePath(standata, mustWork = TRUE)
  } else if (!is.list(standata)) {
    cli::cli_abort("{.arg standata} must be a data list or JSON path.")
  }
  if (!is.null(subsampling) && !inherits(subsampling, "stan_subsampling"))
    cli::cli_abort("{.arg subsampling} must come from {.fn stan_subsampling}.")
  structure(list(path_to_stanmodel = path_to_stanmodel, standata = standata,
                 subsampling = subsampling, compile_options = .validate_compile_options(compile_options)),
            class = "stan_pdmp_model")
}

.new_pdmp_flow <- function(type, d, mean, cov, refresh_rate = NULL, scheme = NULL) {
  if (!is.null(d)) {
    d <- cast_integer(d, n = 1)
    validate_type(d, type = "integer", n = 1, positive = TRUE)
  }
  if (!is.null(mean)) {
    if (!is.numeric(mean) || is.complex(mean) || !is.null(dim(mean)) || !length(mean) || any(!is.finite(mean)))
      cli::cli_abort("{.arg mean} must be a finite numeric vector.")
    if (is.null(d)) d <- length(mean)
    if (length(mean) != d) cli::cli_abort("{.arg mean} must have length {d}.")
    mean <- as.numeric(mean)
  }
  if (!is.null(cov)) {
    if (!is.matrix(cov) || !is.numeric(cov) || is.complex(cov) || !nrow(cov) || any(!is.finite(cov)) ||
        !isSymmetric(cov) || inherits(try(chol(cov), silent = TRUE), "try-error"))
      cli::cli_abort("{.arg cov} must be a finite positive-definite symmetric matrix.")
    if (is.null(d)) d <- nrow(cov)
    if (nrow(cov) != d) cli::cli_abort("{.arg cov} must be a {d} by {d} matrix.")
    cov <- matrix(as.numeric(cov), nrow = d)
  }
  if (!is.null(refresh_rate)) .validate_nonnegative_scalar(refresh_rate, "refresh_rate")
  if (identical(scheme, "diagonal") && !is.null(cov) && any(cov[row(cov) != col(cov)] != 0))
    cli::cli_abort("Diagonal adaptation requires a diagonal initial covariance.")
  structure(list(type = type, d = d, mean = mean, cov = cov, refresh_rate = refresh_rate,
                 scheme = scheme), class = "pdmp_flow")
}

.validate_nonnegative_scalar <- function(x, arg) {
  if (!is.numeric(x) || is.complex(x) || length(x) != 1L || !is.finite(x) || x < 0)
    cli::cli_abort("{.arg {arg}} must be a finite nonnegative number.")
}

#' Specify PDMP dynamics
#'
#' @md
#' @param d Optional dimension, checked against the model at sampling time.
#' @param mean Initial reference mean (zero by default).
#' @param cov Initial reference covariance (identity by default).
#' @param refresh_rate Velocity refreshment rate.
#' @param scheme Covariance adaptation scheme.
#' @return A flow specification for [pdmp_sample()] or [brm_pdmp()]. Dense
#'   preconditioned variants are currently supported by [brm_pdmp()].
#' @export
zigzag <- function(d = NULL, mean = NULL, cov = NULL) {
  .new_pdmp_flow("ZigZag", d, mean, cov)
}

#' @rdname zigzag
#' @export
bouncy_particle <- function(d = NULL, mean = NULL, cov = NULL, refresh_rate = 1) {
  .new_pdmp_flow("BouncyParticle", d, mean, cov, refresh_rate)
}

#' @rdname zigzag
#' @export
boomerang <- function(d = NULL, mean = NULL, cov = NULL, refresh_rate = 0.1) {
  .new_pdmp_flow("Boomerang", d, mean, cov, refresh_rate)
}

#' @rdname zigzag
#' @export
adaptive_boomerang <- function(d = NULL, mean = NULL, cov = NULL,
                               scheme = NULL, refresh_rate = 0.1) {
  if (is.null(scheme))
    scheme <- if (is.matrix(cov) && any(cov[row(cov) != col(cov)] != 0)) "fullrank" else "diagonal"
  scheme <- match.arg(scheme, c("diagonal", "fullrank"))
  .new_pdmp_flow("AdaptiveBoomerang", d, mean, cov, refresh_rate, scheme)
}

#' @rdname zigzag
#' @export
preconditioned_zigzag <- function(d = NULL, mean = NULL, cov = NULL) {
  .new_pdmp_flow("PreconditionedZigZag", d, mean, cov)
}

#' @rdname zigzag
#' @export
preconditioned_bps <- function(d = NULL, mean = NULL, cov = NULL, refresh_rate = 1) {
  .new_pdmp_flow("PreconditionedBPS", d, mean, cov, refresh_rate)
}

#' @rdname zigzag
#' @export
dense_preconditioned_zigzag <- function(d = NULL, mean = NULL, cov = NULL) {
  .new_pdmp_flow("DensePreconditionedZigZag", d, mean, cov)
}

#' @rdname zigzag
#' @export
dense_preconditioned_bps <- function(d = NULL, mean = NULL, cov = NULL, refresh_rate = 1) {
  .new_pdmp_flow("DensePreconditionedBPS", d, mean, cov, refresh_rate)
}

#' Specify an event-time strategy
#'
#' @md
#' @param N Number of grid points.
#' @param t_max Maximum grid interval.
#' @param N_min Minimum grid size, defaulting to `min(N, 5)`.
#' @param bound Grid bound type.
#' @param curvature_bound Optional certified nonnegative curvature bound.
#' @param curvature_backend Optional curvature evaluation backend.
#' @param bound_violation Policy for grid bound violations.
#' @param c0 Positive global bound for thinning.
#' @return An event-time strategy specification.
#' @export
grid_thinning_strategy <- function(N = 20L, t_max = 2, N_min = NULL,
                                   bound = c("value_quadratic", "constant"),
                                   curvature_bound = NULL, curvature_backend = NULL,
                                   bound_violation = NULL) {
  N <- cast_integer(N, n = 1)
  validate_type(N, type = "integer", n = 1, positive = TRUE)
  .validate_nonnegative_scalar(t_max, "t_max")
  if (t_max == 0) cli::cli_abort("{.arg t_max} must be positive.")
  if (!is.null(N_min)) {
    N_min <- cast_integer(N_min, n = 1)
    validate_type(N_min, type = "integer", n = 1, positive = TRUE)
    if (N_min > N) cli::cli_abort("{.arg N_min} cannot exceed {.arg N}.")
  }
  if (!is.null(curvature_bound)) .validate_nonnegative_scalar(curvature_bound, "curvature_bound")
  if (!is.null(curvature_backend)) curvature_backend <- match.arg(curvature_backend, c("auto", "exact", "finite_difference"))
  if (identical(curvature_backend, "auto")) curvature_backend <- NULL
  if (!is.null(bound_violation)) bound_violation <- match.arg(bound_violation, c("throw", "shrink", "count"))
  structure(list(type = "GridThinningStrategy", grid_n = N, grid_t_max = as.numeric(t_max),
                 grid_n_min = N_min, grid_bound = match.arg(bound),
                 grid_curvature_bound = if (is.null(curvature_bound)) NULL else as.numeric(curvature_bound),
                 curvature_backend = curvature_backend, grid_bound_violation = bound_violation), class = "pdmp_algorithm")
}

#' @rdname grid_thinning_strategy
#' @export
thinning_strategy <- function(c0 = 1e-2) {
  .validate_nonnegative_scalar(c0, "c0")
  if (c0 == 0) cli::cli_abort("{.arg c0} must be positive.")
  structure(list(type = "ThinningStrategy", c0 = as.numeric(c0)), class = "pdmp_algorithm")
}

#' @rdname grid_thinning_strategy
#' @export
roots_poisson_strategy <- function() {
  structure(list(type = "RootsPoissonStrategy"), class = "pdmp_algorithm")
}

.validate_stick_mask <- function(can_stick) {
  if (!is.null(can_stick) && !(is.logical(can_stick) || is.character(can_stick)))
    cli::cli_abort("{.arg can_stick} must be a logical mask or coefficient names.")
  if (anyNA(can_stick)) cli::cli_abort("{.arg can_stick} cannot contain missing values.")
}

.validate_release_rates <- function(kappa) {
  if (!is.numeric(kappa) || is.complex(kappa) || !is.null(dim(kappa)) || !length(kappa) || anyNA(kappa) || any(kappa < 0))
    cli::cli_abort("{.arg kappa} must be a nonempty vector of nonnegative rates; Inf disables sticking.")
  as.numeric(kappa)
}

#' Wrap an event-time strategy in sticky dynamics
#'
#' @md
#' @param algorithm An event-time strategy.
#' @param kappa Release-rate coefficients. A coordinate with `Inf` cannot stick.
#' @param can_stick Optional logical mask, or coefficient names for Stan and brms models.
#' @param model_prior Alternatively, a [bernoulli()] or [betabernoulli()] prior.
#' @param slab_density_at_zero Slab densities at zero for prior-based sticky
#'   sampling. In [brm_pdmp()] they can be inferred from `prior`.
#' @param slab_prior Dependent slab specification for aggregate sticky sampling.
#' @return A sticky event-time strategy specification.
#' @export
sticky <- function(algorithm, kappa = NULL, can_stick = NULL,
                   model_prior = NULL, slab_density_at_zero = NULL) {
  if (!inherits(algorithm, "pdmp_algorithm") || inherits(algorithm, "pdmp_sticky_algorithm"))
    cli::cli_abort("{.arg algorithm} must be a non-sticky event-time strategy.")
  .validate_stick_mask(can_stick)
  if (!is.null(kappa)) {
    kappa <- .validate_release_rates(kappa)
    if (!is.null(model_prior) || !is.null(slab_density_at_zero))
      cli::cli_abort("Supply either {.arg kappa} or prior information.")
    if (is.logical(can_stick) && length(can_stick) == length(kappa) && any(is.infinite(kappa) & can_stick))
      cli::cli_abort("Infinite {.arg kappa} requires a non-stickable coordinate.")
  } else {
    if (!is.model_prior(model_prior)) cli::cli_abort("Supply {.arg kappa} or a {.arg model_prior}.")
    if (!is.null(slab_density_at_zero)) {
      if (!is.numeric(slab_density_at_zero) || is.complex(slab_density_at_zero) || !length(slab_density_at_zero) ||
          any(!is.finite(slab_density_at_zero)) || any(slab_density_at_zero <= 0))
        cli::cli_abort("{.arg slab_density_at_zero} must contain finite positive densities.")
      slab_density_at_zero <- as.numeric(slab_density_at_zero)
    }
  }
  structure(list(algorithm = algorithm, kappa = kappa, can_stick = can_stick,
                 model_prior = model_prior, slab_density_at_zero = slab_density_at_zero,
                 slab_prior = NULL), class = c("pdmp_sticky_algorithm", "pdmp_algorithm"))
}

#' @rdname sticky
#' @export
aggregate_sticky <- function(algorithm, model_prior, slab_prior, can_stick = NULL) {
  if (!is.slab_prior(slab_prior)) cli::cli_abort("{.arg slab_prior} must be a dependent slab specification.")
  out <- sticky(algorithm, model_prior = model_prior, can_stick = can_stick)
  if (algorithm$type != "GridThinningStrategy") cli::cli_abort("Aggregate sticky sampling requires grid thinning.")
  out$slab_prior <- slab_prior
  class(out) <- c("pdmp_aggregate_sticky", class(out))
  out
}

#' Specify observation subsampling for a brms model
#'
#' @md
#' @param size Number of observations per batch.
#' @param n_anchor_updates Number of anchor updates during warmup.
#' @param use_hcv Use a Hessian control variate.
#' @param use_anchor_bank Retain multiple anchors.
#' @param bank_capacity Maximum number of retained anchors.
#' @return A subsampling specification for [brm_pdmp()].
#' @export
brms_subsampling <- function(size, n_anchor_updates = 0L, use_hcv = FALSE,
                             use_anchor_bank = FALSE, bank_capacity = 20L) {
  size <- cast_integer(size, n = 1)
  n_anchor_updates <- cast_integer(n_anchor_updates, n = 1)
  bank_capacity <- cast_integer(bank_capacity, n = 1)
  validate_type(size, "integer", n = 1, positive = TRUE)
  validate_type(n_anchor_updates, "integer", n = 1)
  if (n_anchor_updates < 0L) cli::cli_abort("{.arg n_anchor_updates} must be nonnegative.")
  validate_type(bank_capacity, "integer", n = 1, positive = TRUE)
  validate_type(use_hcv, "logical", n = 1)
  validate_type(use_anchor_bank, "logical", n = 1)
  if (use_anchor_bank && n_anchor_updates == 0L) cli::cli_abort("An anchor bank requires anchor updates.")
  structure(list(subsample_size = size, n_anchor_updates = n_anchor_updates,
                 use_hcv = use_hcv, use_anchor_bank = use_anchor_bank,
                 bank_capacity = bank_capacity), class = "pdmp_brms_subsampling")
}

# Translate object specifications into the common bridge arguments. Explicit
# legacy parameters cannot override fields owned by a supplied specification.
.reject_spec_conflicts <- function(supplied, fields, label) {
  conflict <- intersect(supplied, fields)
  if (length(conflict)) cli::cli_abort("Arguments {.arg {conflict}} belong inside the {.arg {label}} specification.")
}

.resolve_sampler_specs <- function(flow, algorithm, control, supplied, mode, d = NULL) {
  out <- list(release_rates = NULL, infer_sticky_mask = FALSE)
  if (inherits(flow, "pdmp_flow")) {
    if (mode != "brms" && flow$type %in% c("DensePreconditionedZigZag", "DensePreconditionedBPS"))
      cli::cli_abort("Dense preconditioned dynamics are currently supported by {.fn brm_pdmp}.")
    .reject_spec_conflicts(supplied, c("flow_mean", "flow_cov", "refresh_rate", "adaptive_scheme"), "flow")
    out <- c(out, list(flow = flow$type, flow_mean = flow$mean, flow_cov = flow$cov))
    if (!is.null(flow$d)) {
      if (!is.null(d) && !isTRUE(flow$d == d)) cli::cli_abort("Flow dimension does not match model dimension.")
      control$object_flow_dimension <- flow$d
    }
    if (!is.null(flow$refresh_rate)) control$object_refresh_rate <- flow$refresh_rate
    if (!is.null(flow$scheme)) {
      control$object_adaptive_scheme <- flow$scheme
      out$adaptive_scheme <- flow$scheme
    }
  }
  if (inherits(algorithm, "pdmp_algorithm")) {
    if (inherits(algorithm, "pdmp_sticky_algorithm")) {
      .reject_spec_conflicts(supplied, c("sticky", "can_stick", "model_prior", "parameter_prior", "kappa", "slab_prior"), "algorithm")
      out["release_rates"] <- list(algorithm$kappa)
      out$infer_sticky_mask <- TRUE
      out <- c(out, list(sticky = TRUE, can_stick = algorithm$can_stick,
                         model_prior = algorithm$model_prior, slab_prior = algorithm$slab_prior))
      density_arg <- if (mode == "brms") "kappa" else "parameter_prior"
      out[density_arg] <- list(algorithm$slab_density_at_zero)
      algorithm <- algorithm$algorithm
    }
    .reject_spec_conflicts(supplied, c("c0", "grid_n", "grid_t_max", "grid_bound", "grid_curvature_bound", "curvature_backend"), "algorithm")
    out$algorithm <- algorithm$type
    for (field in intersect(names(algorithm), c("c0", "grid_n", "grid_t_max", "grid_bound", "grid_curvature_bound")))
      out[field] <- algorithm[field]
    if (!is.null(algorithm$curvature_backend)) out$curvature_backend <- algorithm$curvature_backend
    for (field in c("grid_n_min", "grid_bound_violation")) {
      if (!is.null(algorithm[[field]])) {
        control[[field]] <- algorithm[[field]]
      }
    }
  }
  out$control <- control
  out
}

#' Sample a PDMP model
#'
#' Compose a model, deterministic dynamics and event-time strategy. Model and
#' sampler specifications are reusable R objects; each call constructs fresh
#' Julia sampling state.
#'
#' @param model A model from [pdmp_model()].
#' @param flow Dynamics from [zigzag()] or another flow constructor.
#' @param algorithm Event-time strategy from [grid_thinning_strategy()],
#'   [thinning_strategy()] or a sticky strategy.
#' @param T Length of the retained run in continuous-time units.
#' @param t0 Starting time.
#' @param t_warmup Warmup duration before the retained run.
#' @param x0 Optional initial position vector.
#' @param theta0 Optional initial velocity vector.
#' @param seed Optional random seed.
#' @param n_chains Number of chains.
#' @param threaded Whether to run chains in parallel.
#' @param show_progress Whether to show progress.
#' @param materialize Extract the chain skeleton into R immediately, allowing
#'   serialization. Set to `FALSE` to retain the live Julia reference.
#' @param trace_storage Store the path in memory (`"dense"`) or on disk (`"streaming"`).
#' @param streaming_trace_directory Directory for streamed traces.
#' @param streaming_trace_buffer_events Number of events buffered before writing.
#' @param online_summaries Optional [online_summary_options()] for streamed traces.
#' @param support_boundary Controls from [support_boundary_control()].
#' @param control Additional call-local [sampler_control()] settings.
#' @param free0,stored_velocity0 Optional initial sticky state for a Stan model.
#'   Supply both the free-coordinate mask and the stored velocities.
#' @param ... Run settings forwarded to the relevant model method.
#' @return A `pdmp_result` with continuous-time summaries and discretization.
#' @seealso [brm_pdmp()]
#' @examplesIf FALSE
#' model <- pdmp_model(2, function(x) x, function(x) diag(2))
#' alg <- sticky(grid_thinning_strategy(), c(0.5, Inf))
#' result <- pdmp_sample(model, zigzag(), alg, T = 100, seed = 42)
#' inclusion_probs(result)
#' @md
#' @export
pdmp_sample <- function(model, ...) {
  UseMethod("pdmp_sample")
}

#' @export
pdmp_sample.default <- function(model, ...) {
  cli::cli_abort("{.arg model} must be a model from {.fn pdmp_model}.")
}

.require_sampler_specs <- function(flow, algorithm) {
  if (!inherits(flow, "pdmp_flow")) cli::cli_abort("{.arg flow} must come from a flow constructor such as {.fn zigzag}.")
  if (!inherits(algorithm, "pdmp_algorithm")) cli::cli_abort("{.arg algorithm} must come from an algorithm constructor such as {.fn grid_thinning_strategy}.")
}

#' @rdname pdmp_sample
#' @export
pdmp_sample.pdmp_model <- function(model, flow = zigzag(), algorithm = grid_thinning_strategy(),
                                  T = 50000, t0 = 0, t_warmup = 0, x0 = NULL, theta0 = NULL,
                                  seed = NULL, n_chains = 1L, threaded = FALSE, show_progress = TRUE,
                                  materialize = TRUE, trace_storage = c("dense", "streaming"),
                                  streaming_trace_directory = NULL, streaming_trace_buffer_events = 4096L,
                                  online_summaries = NULL, support_boundary = support_boundary_control(),
                                  control = sampler_control(), ...) {
  rlang::check_dots_empty()
  .require_sampler_specs(flow, algorithm)
  .pdmp_sample_manual(model$neg_gradient, d = model$d, hessian = model$hessian,
                      flow = flow, algorithm = algorithm, T = T, t0 = t0,
                      t_warmup = t_warmup, x0 = x0, theta0 = theta0,
                      seed = seed, n_chains = n_chains, threaded = threaded,
                      show_progress = show_progress, materialize = materialize,
                      trace_storage = match.arg(trace_storage),
                      streaming_trace_directory = streaming_trace_directory,
                      streaming_trace_buffer_events = streaming_trace_buffer_events,
                      online_summaries = online_summaries, support_boundary = support_boundary,
                      control = control)
}

#' @rdname pdmp_sample
#' @export
pdmp_sample.stan_pdmp_model <- function(model, flow = zigzag(), algorithm = grid_thinning_strategy(),
                                       T = 50000, t0 = 0, t_warmup = 0, x0 = NULL, theta0 = NULL,
                                       seed = NULL, n_chains = 1L, threaded = FALSE, show_progress = TRUE,
                                       materialize = TRUE, trace_storage = c("dense", "streaming"),
                                       streaming_trace_directory = NULL, streaming_trace_buffer_events = 4096L,
                                       online_summaries = NULL, support_boundary = support_boundary_control(),
                                       control = sampler_control(), free0 = NULL, stored_velocity0 = NULL, ...) {
  rlang::check_dots_empty()
  .require_sampler_specs(flow, algorithm)
  control <- .validate_sampler_control(control)
  run_args <- list(flow = flow, algorithm = algorithm, T = T, t0 = t0,
                   t_warmup = t_warmup, x0 = x0, theta0 = theta0,
                   seed = seed, n_chains = n_chains, threaded = threaded,
                   show_progress = show_progress, materialize = materialize,
                   trace_storage = match.arg(trace_storage),
                   streaming_trace_directory = streaming_trace_directory,
                   streaming_trace_buffer_events = streaming_trace_buffer_events,
                   online_summaries = online_summaries, support_boundary = support_boundary,
                   control = control, free0 = free0, stored_velocity0 = stored_velocity0,
                   warmup_adaptation_interval = control$warmup_adaptation_interval,
                   boomerang_variance_floor_fraction = control$boomerang_variance_floor_fraction,
                   flow_specification = control$flow_specification)
  do.call(.pdmp_sample_stan, c(unclass(model), run_args, model$subsampling$settings))
}
