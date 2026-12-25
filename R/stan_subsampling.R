#' Compile and configure subsampling custom-Stan models
#'
#' `pdmp_subsample_hpp_path()` returns the installed thread-local subset-hook
#' header. `compile_pdmp_stan_model()` compiles a Stan source with the required
#' `--allow-undefined` and `USER_HEADER` settings.
#'
#' @param path Path to a Stan source file.
#' @param compile_options Settings from \code{\link{stan_compile_options}}.
#' @return The header path, or the compiled shared-library path.
#' @name stan_subsampling
#' @export
pdmp_subsample_hpp_path <- function() {
  path <- system.file("stan", "pdmp_subsample.hpp", package = "PDMPSamplersR")
  if (!nzchar(path)) {
    candidate <- file.path("inst", "stan", "pdmp_subsample.hpp")
    if (file.exists(candidate)) path <- normalizePath(candidate)
  }
  if (!nzchar(path) || !file.exists(path)) {
    cli::cli_abort("The installed PDMP Stan subset header could not be found.")
  }
  path
}

#' @rdname stan_subsampling
#' @export
compile_pdmp_stan_model <- function(path, compile_options = stan_compile_options()) {
  compile_options <- .validate_compile_options(compile_options)
  validate_type(path, type = "character", n = 1)
  if (!file.exists(path) || !grepl("\\.stan$", path)) {
    cli::cli_abort("Argument {.arg path} must identify an existing Stan source file.")
  }
  check_for_julia_setup()
  .pdmpsamplers_julia_call(
    "_compile_model_with_header",
    normalizePath(path), pdmp_subsample_hpp_path(), compile_options = unclass(compile_options)
  )
}

#' Certified residual envelope for a subsampling Stan likelihood
#'
#' @param weights Nonnegative component-by-observation curvature weights.
#' @param growth_rates Optional nonnegative growth coefficient per component.
#' @return A declarative residual-envelope specification.
#' @rdname stan_subsampling
#' @export
stan_residual_envelope <- function(weights, growth_rates = NULL) {
  if (is.vector(weights)) weights <- matrix(as.numeric(weights), nrow = 1L)
  if (!is.matrix(weights) || !is.numeric(weights) || length(weights) == 0L ||
      any(!is.finite(weights)) || any(weights < 0)) {
    cli::cli_abort("Argument {.arg weights} must be a nonempty finite nonnegative numeric matrix.")
  }
  if (is.null(growth_rates)) growth_rates <- rep(0, nrow(weights))
  if (!is.numeric(growth_rates) || length(growth_rates) != nrow(weights) ||
      any(!is.finite(growth_rates)) || any(growth_rates < 0)) {
    cli::cli_abort("Argument {.arg growth_rates} must contain one finite nonnegative value per envelope component.")
  }
  structure(
    list(type = "separable", weights = unname(weights),
         growth_rates = as.numeric(growth_rates)),
    class = "stan_residual_envelope"
  )
}

#' Exact observation-subsampling specification for a custom Stan model
#'
#' @param n_observations Total number of subsampling likelihood contributions.
#' @param subsample_size Number drawn without replacement at each proposal.
#' @param prior_standata Prior-only data list or JSON path for the same model.
#' @param residual_envelope A certified object from [stan_residual_envelope()]
#'   or a recognized package provider such as [omrf_residual_envelope()].
#' @param anchor Optional unconstrained anchor.
#' @param n_anchor_updates Number of OMRF anchors prepared during warmup.
#' @param use_anchor_bank Retain prepared anchors and select among them.
#' @param bank_capacity Maximum number of retained anchors.
#' @param anchor_selection_policy `"adaptive"` selects using event history and
#'   envelopes; `"position"` selects by position from a frozen bank.
#' @param position_anchor_bank_spec A saved [position_anchor_bank()] specification.
#'   Restoration requires zero warmup and a matching target.
#' @param main_anchor_refresh_distance Positive distance for preparing a new
#'   anchor during retained sampling; `Inf` disables it.
#' @param require_no_main_full_data Fail if retained sampling evaluates the full
#'   target gradient or prepares a new anchor.
#' @param diagnostic_window Width of retained-phase diagnostic windows; zero disables them.
#' @return A validated observation-subsampling specification.
#' @md
#' @rdname stan_subsampling
#' @export
stan_subsampling <- function(n_observations, subsample_size,
                                    prior_standata, residual_envelope,
                                    anchor = NULL, n_anchor_updates = 0L,
                                    use_anchor_bank = FALSE, bank_capacity = 8L,
                                    anchor_selection_policy = c("adaptive", "position"),
                                    position_anchor_bank_spec = NULL,
                                    main_anchor_refresh_distance = Inf,
                                    require_no_main_full_data = FALSE,
                                    diagnostic_window = 0) {
  if (!rlang::is_integerish(n_observations, n = 1L, finite = TRUE) ||
      n_observations < 2L) {
    cli::cli_abort("Argument {.arg n_observations} must be an integer of at least 2.")
  }
  if (!rlang::is_integerish(subsample_size, n = 1L, finite = TRUE) ||
      subsample_size < 1L || subsample_size > n_observations) {
    cli::cli_abort("Argument {.arg subsample_size} must satisfy 1 <= m <= N.")
  }
  n_observations <- as.integer(n_observations)
  subsample_size <- as.integer(subsample_size)
  if (missing(prior_standata) || is.null(prior_standata)) {
    cli::cli_abort("Argument {.arg prior_standata} is required.")
  }
  if (!inherits(residual_envelope, "stan_residual_envelope")) {
    cli::cli_abort("Argument {.arg residual_envelope} must be a certified package residual-envelope object.")
  }
  if (inherits(residual_envelope, "omrf_residual_envelope")) {
    n_persons <- residual_envelope$n_persons
    n_nodes <- residual_envelope$n_nodes
    if (!rlang::is_integerish(n_persons, n = 1L, finite = TRUE) ||
        n_persons < 1L ||
        !rlang::is_integerish(n_nodes, n = 1L, finite = TRUE) ||
        n_nodes < 1L) {
      cli::cli_abort("OMRF envelopes require positive integer n_persons and n_nodes metadata.")
    }
    if (n_observations != n_persons) {
      cli::cli_abort(paste0("OMRF person factorization requires ", n_persons,
        " likelihood contributions; received ", n_observations, "."))
    }
  } else if (is.null(residual_envelope$weights) ||
             ncol(residual_envelope$weights) != n_observations) {
    cli::cli_abort("Residual-envelope weights must have one column per observation.")
  }
  if (!is.null(anchor) && (!is.numeric(anchor) || any(!is.finite(anchor)))) {
    cli::cli_abort("Argument {.arg anchor} must be NULL or a finite numeric vector.")
  }
  if (inherits(residual_envelope, "omrf_residual_envelope")) {
    residual_envelope <- .attach_omrf_analytic_prior(
      residual_envelope, prior_standata, "prior_standata")
  }
  n_anchor_updates <- cast_integer(n_anchor_updates, n = 1L)
  validate_type(n_anchor_updates, "integer", n = 1L)
  if (n_anchor_updates < 0L) cli::cli_abort("{.arg n_anchor_updates} must be nonnegative.")
  bank_capacity <- cast_integer(bank_capacity, n = 1L)
  validate_type(bank_capacity, "integer", n = 1L, positive = TRUE)
  validate_type(use_anchor_bank, "logical", n = 1L)
  validate_type(require_no_main_full_data, "logical", n = 1L)
  anchor_selection_policy <- match.arg(anchor_selection_policy)
  if (anchor_selection_policy == "position" && !use_anchor_bank)
    cli::cli_abort("Position-based anchor selection requires {.arg use_anchor_bank = TRUE}.")
  if (!is.null(position_anchor_bank_spec) && anchor_selection_policy != "position")
    cli::cli_abort("{.arg position_anchor_bank_spec} requires position-based anchor selection.")
  if (use_anchor_bank && n_anchor_updates == 0L && is.null(position_anchor_bank_spec))
    cli::cli_abort("An anchor bank requires anchor updates or a saved bank specification.")
  if (!is.numeric(main_anchor_refresh_distance) || length(main_anchor_refresh_distance) != 1L ||
      is.na(main_anchor_refresh_distance) || main_anchor_refresh_distance <= 0)
    cli::cli_abort("{.arg main_anchor_refresh_distance} must be positive or Inf.")
  if (is.finite(main_anchor_refresh_distance) && !use_anchor_bank)
    cli::cli_abort("Main-phase anchor refresh requires {.arg use_anchor_bank = TRUE}.")
  .validate_nonnegative_scalar(diagnostic_window, "diagnostic_window")
  if (n_anchor_updates > 0L && !inherits(residual_envelope, "omrf_residual_envelope"))
    cli::cli_abort("Anchor updates currently require an analytic OMRF residual envelope.")
  settings <- list(subsampling_anchor_updates = n_anchor_updates,
                   subsampling_use_anchor_bank = use_anchor_bank,
                   subsampling_anchor_bank_capacity = bank_capacity,
                   subsampling_anchor_selection_policy = anchor_selection_policy,
                   subsampling_position_anchor_bank_spec = position_anchor_bank_spec,
                   subsampling_main_anchor_refresh_distance = main_anchor_refresh_distance,
                   subsampling_require_no_main_full_data = require_no_main_full_data,
                   subsampling_diagnostic_window = diagnostic_window)
  structure(list(
    n_observations = n_observations, subsample_size = subsample_size,
    prior_standata = prior_standata, residual_envelope = residual_envelope,
    anchor = if (is.null(anchor)) NULL else as.numeric(anchor), settings = settings
  ), class = "stan_subsampling")
}

.attach_omrf_analytic_prior <- function(spec, standata, argument = "standata") {
  if (!is.list(standata)) {
    cli::cli_abort("Analytic OMRF priors require {.arg {argument}} as a named list.")
  }
  required <- c("prior_threshold_alpha", "prior_threshold_beta")
  if (!all(required %in% names(standata))) {
    cli::cli_abort("Analytic OMRF priors require threshold alpha and beta data.")
  }
  # The OMRF simulation data can intentionally carry both independent-prior
  # and node-scale fields so that the same generated data object can be routed
  # to either Stan model.  For the native full-gradient independent model,
  # `prior_cauchy_scale` is the model-defining field and must take precedence;
  # node-scale prior-only data are stripped by `make_prior_stan_data()` before
  # this helper is called for the dependent route.
  interaction <- if (!is.null(standata$prior_cauchy_scale)) {
    list(type = "cauchy", scale = standata$prior_cauchy_scale)
  } else if (!is.null(standata$slab_base_scale) &&
             !is.null(standata$prior_global_scale_sd) &&
             !is.null(standata$prior_node_scale_sd)) {
    # Half-normal global and node scales (omrf_node_shared.stan).
    list(
      type = "node_scale_gaussian",
      scale = standata$slab_base_scale,
      global_scale_sd = standata$prior_global_scale_sd,
      node_scale_sd = standata$prior_node_scale_sd,
      node_scale_prior = "halfnormal"
    )
  } else if (!is.null(standata$slab_base_scale) &&
             !is.null(standata$prior_node_scale_sd)) {
    # No global scale and lognormal(0, prior_node_scale_sd) node scales.
    list(
      type = "node_scale_gaussian",
      scale = standata$slab_base_scale,
      node_scale_sd = standata$prior_node_scale_sd,
      node_scale_prior = "lognormal"
    )
  } else if (!is.null(standata$prior_interaction_sd)) {
    list(type = "gaussian", scale = standata$prior_interaction_sd)
  } else {
    cli::cli_abort(paste0(
      "The requested analytic OMRF prior is not a supported independent ",
      "Cauchy/Gaussian or node-scale Gaussian prior."))
  }
  values <- c(standata[required], interaction$scale,
              interaction$global_scale_sd, interaction$node_scale_sd)
  if (any(!vapply(values, function(value) {
    is.numeric(value) && length(value) == 1L && is.finite(value) && value > 0
  }, logical(1)))) {
    cli::cli_abort("Analytic OMRF prior parameters must be finite and positive.")
  }
  spec$analytic_prior <- list(
    type = interaction$type,
    threshold_alpha = standata$prior_threshold_alpha,
    threshold_beta = standata$prior_threshold_beta,
    interaction_scale = interaction$scale,
    global_scale = if (!is.null(interaction$global_scale_sd))
      "global_scale" else NULL,
    node_scale = if (identical(interaction$type, "node_scale_gaussian"))
      "node_scale" else NULL,
    global_scale_sd = interaction$global_scale_sd,
    node_scale_sd = interaction$node_scale_sd,
    node_scale_prior = interaction$node_scale_prior)
  spec
}

#' OMRF person-level residual envelope
#'
#' Specifies exact subsampling for an ordinal Markov random field (OMRF)
#' likelihood with one likelihood contribution per person. The residual of a
#' person's gradient is taken relative to an analytic, undamped Hessian control
#' variate at the anchor, and every grid cell gets a certified roof on the
#' summed residual rates.
#' Threshold and interaction arguments are Stan unconstrained block names and
#' are resolved at sampler initialization. The prior gradient is analytic, so
#' `prior_standata` passed to [stan_subsampling()] must follow one of the
#' package's OMRF prior contracts.
#'
#' @param X Integer person-by-node matrix encoded from zero.
#' @param seen Number of observed categories per node.
#' @param thresholds Threshold parameter block name.
#' @param interactions Interaction parameter block name; edge order is the
#'   upper triangle `(1,2), (1,3), ..., (P-1,P)`.
#' @param exact_selected_refinement If `TRUE` (default), the selected person's
#'   residual is evaluated once while thinning against the subset bound and
#'   reused for the candidate rate. `FALSE` thins against the drawn roof only.
#' @param person_signed_roof Linear BPS certificate policy. Signed node
#'   residual endpoints are summed within each person before taking an
#'   absolute bound; the factor-summed certificate remains a valid fallback.
#'   The estimator and retained target are unchanged. Other flows keep the
#'   ordinary roof.
#' @param signed_only_person_roof Linear BPS policy which builds the certified
#'   signed whole-person endpoint roof without also building the factor-summed
#'   fallback table. It preserves the estimator and uses pointwise factor
#'   refinement for the selected person. Requires `person_signed_roof = TRUE`.
#' @param joint_signed_group_size Linear BPS joint signed marked roof. Use `4`
#'   for fixed seeded groups of four, `16`, `32` or `64` for weighted ragged
#'   groups, or `0` to keep the ordinary scheduler. Requires
#'   `signed_only_person_roof = TRUE`.
#' @param shared_current_categorical Evaluator that reuses current categorical
#'   moments for exact active-neighbour patterns. Requires joint groups.
#' @return A certified Stan residual-envelope specification.
#' @rdname stan_subsampling
#' @export
omrf_residual_envelope <- function(X, seen, thresholds, interactions,
                                   exact_selected_refinement = TRUE,
                                   person_signed_roof = FALSE,
                                   signed_only_person_roof = FALSE,
                                   joint_signed_group_size = 0L,
                                   shared_current_categorical = FALSE) {
  for (name in c("exact_selected_refinement", "person_signed_roof",
                 "signed_only_person_roof", "shared_current_categorical")) {
    value <- get(name)
    if (!is.logical(value) || length(value) != 1L || is.na(value)) {
      cli::cli_abort("Argument {.arg {name}} must be TRUE or FALSE.")
    }
  }
  if (signed_only_person_roof && !person_signed_roof) {
    cli::cli_abort(
      "{.arg signed_only_person_roof} requires {.arg person_signed_roof = TRUE}.")
  }
  if (!rlang::is_integerish(joint_signed_group_size, n = 1L,
                           finite = TRUE) ||
      !joint_signed_group_size %in% c(0L, 4L, 16L, 32L, 64L)) {
    cli::cli_abort("Argument {.arg joint_signed_group_size} must be 0, 4, 16, 32, or 64.")
  }
  if (joint_signed_group_size == 4L &&
      (!signed_only_person_roof || nrow(X) %% 4L != 0L)) {
    cli::cli_abort(paste0("Joint groups of four require a ",
      "divisible signed-only person-HCV population."))
  }
  if (shared_current_categorical && joint_signed_group_size == 0L) {
    cli::cli_abort("Shared-current categorical evaluation requires joint groups.")
  }
  if (joint_signed_group_size >= 16L &&
      !(shared_current_categorical && signed_only_person_roof &&
        nrow(X) >= 2L * joint_signed_group_size && all(seen == 4L))) {
    cli::cli_abort(paste0("Grouped joint signed bounds require N >= 2m, four categories per node, ",
      "and shared-current signed-only person roofs."))
  }
  if (!is.matrix(X) || !is.numeric(X) || any(!is.finite(X)) || any(X != floor(X))) {
    cli::cli_abort("Argument {.arg X} must be a finite integer-valued person-by-node matrix.")
  }
  X <- matrix(as.integer(X), nrow(X), ncol(X))
  if (!rlang::is_integerish(seen, n = ncol(X), finite = TRUE) || any(seen < 1L)) {
    cli::cli_abort("Argument {.arg seen} must contain one positive category count per node.")
  }
  seen <- as.integer(seen)
  for (j in seq_len(ncol(X))) {
    if (any(X[, j] < 0L | X[, j] >= seen[j])) {
      cli::cli_abort("Column {j} of {.arg X} must be encoded in 0:(seen[j]-1).")
    }
  }
  if (!is.character(thresholds) || length(thresholds) != 1L ||
      !is.character(interactions) || length(interactions) != 1L) {
    cli::cli_abort("Arguments {.arg thresholds} and {.arg interactions} must be scalar block names.")
  }
  P <- ncol(X)
  edges <- if (P > 1L) {
    do.call(rbind, lapply(seq_len(P - 1L), function(j) {
      cbind(j, seq.int(j + 1L, P))
    }))
  } else {
    matrix(integer(), nrow = 0L, ncol = 2L)
  }

  factor_weights <- matrix(1, nrow = P, ncol = nrow(X))
  envelope <- stan_residual_envelope(factor_weights)
  envelope$type <- "omrf"
  envelope$person_signed_roof <- person_signed_roof
  if (signed_only_person_roof)
    envelope$signed_only_person_roof <- TRUE
  if (joint_signed_group_size > 0L)
    envelope$joint_signed_group_size <- as.integer(joint_signed_group_size)
  if (shared_current_categorical)
    envelope$shared_current_categorical <- TRUE
  envelope$X <- X
  envelope$seen <- seen
  envelope$thresholds <- thresholds
  envelope$interactions <- interactions
  envelope$n_persons <- nrow(X)
  envelope$n_nodes <- P
  envelope$edge_order <- edges
  envelope$node_weights <- unname(factor_weights)
  envelope$exact_selected_refinement <- exact_selected_refinement
  class(envelope) <- c("omrf_residual_envelope", "stan_residual_envelope")
  envelope
}

.resolve_unconstrained_spec <- function(spec, unc_names, arg = "parameters") {
  if (is.null(spec)) return(seq_along(unc_names))
  if (rlang::is_integerish(spec)) {
    idx <- as.integer(spec)
    if (any(idx < 1L | idx > length(unc_names))) {
      cli::cli_abort("Integer {.arg {arg}} values must lie in 1:{length(unc_names)}.")
    }
  } else if (is.character(spec)) {
    idx <- unlist(lapply(spec, function(value) {
      exact <- which(unc_names == value)
      if (length(exact)) return(exact)
      prefix <- which(startsWith(unc_names, paste0(value, ".")) |
                      startsWith(unc_names, paste0(value, "[")))
      if (!length(prefix)) {
        cli::cli_abort("{.arg {arg}} value {.val {value}} did not match an unconstrained name or block prefix.")
      }
      prefix
    }), use.names = FALSE)
  } else {
    cli::cli_abort("Argument {.arg {arg}} must be NULL, character, or integer.")
  }
  if (anyDuplicated(idx)) cli::cli_abort("Resolved {.arg {arg}} coordinates contain duplicates.")
  idx
}

#' Inspect Stan unconstrained parameter mappings
#'
#' @param path_to_stanmodel Stan source or compiled-library path.
#' @param standata Named data list or JSON path.
#' @param parameters Optional unconstrained names, block prefixes, or indices.
#' @return A data frame with resolved 1-based indices and names.
#' @rdname stan_subsampling
#' @export
stan_parameter_mapping <- function(path_to_stanmodel, standata,
                                   parameters = NULL) {
  validate_type(path_to_stanmodel, type = "character", n = 1)
  data_path <- standata
  temporary <- FALSE
  if (is.list(standata)) {
    data_path <- tempfile(fileext = ".json")
    write_stan_json(standata, data_path)
    temporary <- TRUE
  }
  if (temporary) on.exit(unlink(data_path), add = TRUE)
  check_for_julia_setup()
  model_path <- normalizePath(path_to_stanmodel, mustWork = TRUE)
  if (grepl("\\.stan$", model_path)) {
    code <- paste(readLines(model_path, warn = FALSE), collapse = "\n")
    model_path <- if (grepl("pdmp_get_subsample_", code, fixed = TRUE)) {
      compile_pdmp_stan_model(model_path)
    } else {
      .pdmpsamplers_julia_call("_compile_model", model_path)
    }
  }
  unc_names <- .pdmpsamplers_julia_call(
    "r_get_param_unc_names", model_path, normalizePath(data_path, mustWork = TRUE)
  )
  idx <- .resolve_unconstrained_spec(parameters, unc_names)
  data.frame(index = idx, name = unc_names[idx], stringsAsFactors = FALSE)
}

#' Diagnose a subsampling custom-Stan gradient and envelope
#'
#' Evaluates the persistent full, prior-only, and selected Stan modes at one
#' position without starting a sampler. The selected likelihood gradient is
#' unscaled; `selected_scale` reports the `N / m` factor applied by Julia when
#' forming the subsampling gradient. The residual event-rate diagnostic uses the
#' same typed envelope and trajectory geometry as sampling.
#'
#' @param path_to_stanmodel Stan source or compiled-library path containing the
#'   package subset hook.
#' @param standata Full-likelihood Stan data list or JSON path.
#' @param subsampling A specification from [stan_subsampling()].
#' @param position Finite unconstrained parameter vector.
#' @param subset One-based observation indices, with exactly the configured
#'   subsample size and no duplicates.
#' @param velocity Finite diagnostic velocity. Defaults to a vector of ones.
#' @param flow Supported subsampling flow used for the rate diagnostic.
#' @param flow_mean Optional flow mean.
#' @param flow_cov Optional flow covariance.
#' @param phase Diagnostic sampling phase. For staged HCV specifications,
#'   `"main"` activates HCV and `"warmup"` uses the first-order fallback.
#' @return A list of gradient-closure, residual-rate, envelope, and construction
#'   diagnostics.
#' @export
stan_subsampling_diagnostics <- function(path_to_stanmodel, standata,
                                    subsampling, position, subset,
                                    velocity = NULL,
                                    flow = c("ZigZag", "BouncyParticle",
                                             "AdaptiveBoomerang"),
                                    flow_mean = NULL, flow_cov = NULL,
                                    phase = c("main", "warmup")) {
  validate_type(path_to_stanmodel, type = "character", n = 1)
  if (!inherits(subsampling, "stan_subsampling")) {
    cli::cli_abort("Argument {.arg subsampling} must be created by {.fn stan_subsampling}.")
  }
  if (!is.numeric(position) || !length(position) || any(!is.finite(position))) {
    cli::cli_abort("Argument {.arg position} must be a nonempty finite numeric vector.")
  }
  if (!rlang::is_integerish(subset, n = subsampling$subsample_size,
                            finite = TRUE) ||
      any(subset < 1L | subset > subsampling$n_observations) ||
      anyDuplicated(subset)) {
    cli::cli_abort("Argument {.arg subset} must contain exactly m distinct indices in 1:N.")
  }
  if (is.null(velocity)) velocity <- rep(1, length(position))
  if (!is.numeric(velocity) || length(velocity) != length(position) ||
      any(!is.finite(velocity))) {
    cli::cli_abort("Argument {.arg velocity} must be finite and match {.arg position}.")
  }
  flow <- match.arg(flow)
  phase <- match.arg(phase)
  if (is.null(flow_mean)) flow_mean <- rep(0, length(position))
  if (is.null(flow_cov)) flow_cov <- diag(length(position))

  write_data <- function(data) {
    if (!is.list(data)) {
      validate_type(data, type = "character", n = 1)
      return(normalizePath(data, mustWork = TRUE))
    }
    path <- tempfile(fileext = ".json")
    write_stan_json(data, path)
    path
  }
  full_data <- write_data(standata)
  prior_data <- write_data(subsampling$prior_standata)
  temporary_data <- c(
    if (is.list(standata)) full_data else character(),
    if (is.list(subsampling$prior_standata)) prior_data else character()
  )
  if (length(temporary_data)) on.exit(unlink(temporary_data), add = TRUE)

  check_for_julia_setup()
  model_path <- normalizePath(path_to_stanmodel, mustWork = TRUE)
  if (grepl("\\.stan$", model_path)) {
    model_path <- compile_pdmp_stan_model(model_path)
  }
  JuliaCall::julia_assign("_diagnostic_model", model_path)
  JuliaCall::julia_assign("_diagnostic_full_data", full_data)
  JuliaCall::julia_assign("_diagnostic_prior_data", prior_data)
  JuliaCall::julia_assign("_diagnostic_subsampling", subsampling)
  JuliaCall::julia_assign("_diagnostic_position", as.numeric(position))
  JuliaCall::julia_assign("_diagnostic_subset", as.integer(subset))
  JuliaCall::julia_assign("_diagnostic_velocity", as.numeric(velocity))
  JuliaCall::julia_assign("_diagnostic_flow", flow)
  JuliaCall::julia_assign("_diagnostic_flow_mean", as.numeric(flow_mean))
  JuliaCall::julia_assign("_diagnostic_flow_cov", flow_cov)
  JuliaCall::julia_assign("_diagnostic_phase", phase)
  result <- .pdmpsamplers_julia_eval(
    "PDMPSamplersRBridge.r_stan_subsampling_diagnostics(
      _diagnostic_model, _diagnostic_full_data, _diagnostic_prior_data,
      _diagnostic_subsampling, _diagnostic_position, _diagnostic_subset,
      _diagnostic_velocity, _diagnostic_flow, _diagnostic_flow_mean,
      _diagnostic_flow_cov, _diagnostic_phase
    );"
  )
  if (is.environment(result)) result <- as.list(result)
  result
}
