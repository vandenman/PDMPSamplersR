# Analytic subsampling-family BridgeStan provider. Included inside
# PDMPSamplersRBridge after the shared BridgeStan and sampler helpers.

include("design_envelope.jl")
include("column_envelope.jl")
include("affine_prior.jl")
include("group_logit.jl")

mutable struct SubsamplingBridgeCallCounts
    analytic_residual::Int
    prior_gradient::Int
    prior_hvp::Int
    full_gradient::Int
    anchor_preparations::Int
    anchor_activations::Int
end
SubsamplingBridgeCallCounts() = SubsamplingBridgeCallCounts(0, 0, 0, 0, 0, 0)

mutable struct SubsamplingBridgeStanContext{F}
    sm_full::BridgeStan.StanModel
    sm_prior::BridgeStan.StanModel
    predictor_designs::Vector{Matrix{Float64}}
    predictor_indices::Vector{Vector{Int}}
    sparse_rows::Vector{Union{Nothing,SparseMatrixCSC{Float64,Int}}}
    logsd::Union{Nothing,Vector{Int}}
    predictor_operator_norms::Vector{Float64}
    d::Int
    offsets::Matrix{Float64}
    response::Matrix{Float64}
    known_se::Vector{Float64}
    observation_multipliers::Vector{Float64}
    N::Int
    m::Int
    anchor::Vector{Float64}
    anchor_predictors::Matrix{Float64}
    anchor_kernel_values::Matrix{Float64}
    anchor_envelope::Union{Nothing,PDMPSamplers.AbstractResidualEnvelope}
    likelihood_hessian::Union{Nothing,Matrix{Float64},SparseMatrixCSC{Float64,Int}}
    design_bound::Bool
    column_bound::Bool
    use_hcv::Bool
    hcv_damping::Float64
    predictor_buffer::Vector{Float64}
    hcv_displacement::Vector{Float64}
    hcv_product::Vector{Float64}
    hcv_direction_product::Vector{Float64}
    full_anchor::Vector{Float64}
    prior_anchor::Vector{Float64}
    prior_x::Vector{Float64}
    calls::SubsamplingBridgeCallCounts
end

struct SubsamplingBridgeAnchorState
    anchor::Vector{Float64}
    anchor_predictors::Matrix{Float64}
    anchor_kernel_values::Matrix{Float64}
    full_anchor::Vector{Float64}
    prior_anchor::Vector{Float64}
    envelope::PDMPSamplers.AbstractResidualEnvelope
    likelihood_hessian::Union{Nothing,Matrix{Float64},SparseMatrixCSC{Float64,Int}}
end

mutable struct SubsamplingBridgeAnchorEntry
    state::SubsamplingBridgeAnchorState
    age::Int
end

mutable struct SubsamplingBridgeAnchorManager{C}
    ctx::C
    entries::Vector{SubsamplingBridgeAnchorEntry}
    active_idx::Int
    capacity::Int
    proposal::Vector{Float64}
    main_activations::Int
end

function _subsampling_predictor_operator_norms(
        designs::Vector{Matrix{Float64}}, indices::Vector{Vector{Int}},
        N::Int, d::Int)
    K = length(designs)
    operator_norms = Vector{Float64}(undef, N)
    if K == 1
        # The operator norm of a d×1 predictor is its Euclidean row norm.
        design = only(designs)
        @inbounds for i in 1:N
            operator_norms[i] = sqrt(sum(abs2, @view design[i, :]))
        end
        return operator_norms
    end
    workspace = zeros(d, K)
    @inbounds for i in 1:N
        fill!(workspace, 0.0)
        for k in 1:K
            design = designs[k]
            active = indices[k]
            for column in eachindex(active)
                workspace[active[column], k] = design[i, column]
            end
        end
        operator_norms[i] = opnorm(workspace)
    end
    return operator_norms
end

@inline function _reference_category_softmax!(out, logits)
    maximum_eta = max(0.0, maximum(logits))
    denominator = exp(-maximum_eta)
    for k in eachindex(logits)
        denominator += exp(logits[k] - maximum_eta)
    end
    for k in eachindex(out, logits)
        out[k] = exp(logits[k] - maximum_eta) / denominator
    end
    return out
end

function _fill_subsampling_anchor_cache!(ctx::SubsamplingBridgeStanContext{F}, anchor,
        predictors::AbstractMatrix, kernels::AbstractMatrix) where {F}
    N, K = ctx.N, length(ctx.predictor_designs)
    @inbounds for i in 1:N, k in 1:K
        predictors[i, k] = _subsampling_eta(ctx, i, k, anchor)
    end
    if F in (:bernoulli, :binomial, :independent_bernoulli)
        @inbounds for i in 1:N, k in 1:K
            kernels[i, k] = LogExpFunctions.logistic(predictors[i, k])
        end
    elseif F === :poisson
        @inbounds for i in 1:N
            kernels[i, 1] = exp(predictors[i, 1])
        end
    elseif F in (:categorical, :multinomial)
        @inbounds for i in 1:N
            _reference_category_softmax!(@view(kernels[i, :]), @view(predictors[i, :]))
        end
    end
    return nothing
end

# Keep the dense design for setup and BLAS. A transposed CSC gives contiguous
# access to each observation during repeated residual evaluations.
function _sparse_rows(X)
    size(X,2) >= 8 && 4count(!iszero,X) <= length(X) || return nothing
    return sparse(transpose(X))
end

function _new_subsampling_bss_context(lib_path_std::String,
        data_full_file::String, data_prior_file::String,
        family::Symbol, predictor_designs::Vector{Matrix{Float64}},
        predictor_indices::Vector{Vector{Int}}, d::Int,
        offsets::Matrix{Float64}, response::Matrix{Float64}, known_se::Vector{Float64},
        observation_multipliers::Vector{Float64},
        N::Int, m::Int, anchor::Vector{Float64};
        use_hcv::Bool=false, hcv_damping::Real=d, design_bound::Bool=true, column_bound::Bool=false,
        group_index=nothing, group_value=nothing, group_logsd=nothing, prepare_anchor=true)
    K = length(predictor_designs)
    K == length(predictor_indices) || throw(DimensionMismatch(
        "predictor designs and active-coordinate indices must have equal length"))
    all(size(design, 1) == N for design in predictor_designs) ||
        throw(DimensionMismatch("each compact predictor design must have N rows"))
    all(size(predictor_designs[k], 2) == length(predictor_indices[k]) for k in 1:K) ||
        throw(DimensionMismatch("compact predictor columns must match active indices"))
    all(all(i -> 1 <= i <= d, active) && issorted(active) && allunique(active)
        for active in predictor_indices) || throw(ArgumentError(
        "predictor indices must be sorted unique coordinates in 1:d"))
    size(offsets) == (N, K) || throw(DimensionMismatch(
        "offset matrix must have size (N, K)"))
    size(response, 1) == N || throw(DimensionMismatch("response must have N rows"))
    length(observation_multipliers) == N || throw(DimensionMismatch(
        "observation multiplier vector must have length N"))
    any(x -> !isfinite(x) || x < 0, observation_multipliers) &&
        throw(ArgumentError("observation multipliers must be finite and nonnegative"))
    if use_hcv && !(family in (:bernoulli, :binomial) && K == 1)
        throw(ArgumentError(
            "analytic subsampling HCV requires a one-predictor Bernoulli or binomial likelihood"))
    end
    isfinite(hcv_damping) && hcv_damping > 0 || throw(ArgumentError(
        "analytic subsampling HCV damping must be finite and positive"))
    operator_norms = _subsampling_predictor_operator_norms(
        predictor_designs, predictor_indices, N, d)
    sparse_rows = Union{Nothing,SparseMatrixCSC{Float64,Int}}[_sparse_rows(X) for X in predictor_designs]
    logsd = isnothing(group_logsd) ? nothing : collect(Int,group_logsd)
    if !isnothing(logsd)
        !isnothing(group_index) && design_bound ||
            throw(ArgumentError("Estimated group scales require grid thinning"))
        length(logsd)==d && all(h -> h==0 || (1<=h<=d && logsd[h]==0),logsd) ||
            throw(ArgumentError("Invalid group scale coordinates"))
        all(v -> 0<=v<=1,response) || throw(ArgumentError("Expected response proportions"))
    end
    if !isnothing(group_index)
        family in (:bernoulli,:binomial) && K==1 || throw(ArgumentError("Expected one logit predictor"))
        size(group_index)==size(group_value) && size(group_index,1)==N ||
            throw(DimensionMismatch("invalid group predictors"))
        # Group indices already refer to unconstrained coordinates. Combine
        # them with the population columns without constructing an N × d array.
        obs,col,val = findnz(sparse(only(predictor_designs)))
        ids = only(predictor_indices)[col]
        for k in axes(group_index,2), i in 1:N
            j = Int(group_index[i,k])
            1<=j<=d || throw(ArgumentError("group coordinate outside model"))
            a = group_value[i,k]
            isfinite(a) || throw(ArgumentError("nonfinite group coefficient"))
            iszero(a) && continue
            push!(ids,j); push!(obs,i); push!(val,a)
        end
        rows = sparse(ids,obs,val,d,N)
        sparse_rows[1] = rows
        predictor_indices = [collect(1:d)]
        for i in 1:N
            operator_norms[i] = norm(view(nonzeros(rows),nzrange(rows,i)))
        end
    end
    ctx = SubsamplingBridgeStanContext{family}(
        lock(_BRIDGESTAN_CALL_LOCK) do
            BridgeStan.StanModel(lib_path_std, data_full_file; warn=false)
        end,
        lock(_BRIDGESTAN_CALL_LOCK) do
            BridgeStan.StanModel(lib_path_std, data_prior_file; warn=false)
        end,
        predictor_designs, predictor_indices, sparse_rows, logsd, operator_norms, d,
        offsets, response, known_se,
        observation_multipliers, N, m, copy(anchor),
        zeros(N, K), zeros(N, K), nothing, nothing, design_bound, column_bound, use_hcv,
        Float64(hcv_damping), zeros(K), zeros(d), zeros(d), zeros(d),
        zeros(d), zeros(d), zeros(d), SubsamplingBridgeCallCounts())
    prepare_anchor || return ctx
    initial = _prepare_subsampling_anchor(ctx, anchor; count_preparation=false)
    _install_subsampling_anchor_state!(ctx, initial)
    return ctx
end

function _subsampling_eta(ctx, i, k, x)
    value = ctx.offsets[i, k]
    design = ctx.predictor_designs[k]
    indices = ctx.predictor_indices[k]
    rows = ctx.sparse_rows[k]
    logsd = ctx isa SubsamplingBridgeStanContext ? ctx.logsd : nothing
    if !isnothing(logsd)
        X = something(rows)
        for p in nzrange(X,i)
            j = rowvals(X)[p]
            h = logsd[j]
            value += nonzeros(X)[p] * x[j] * (iszero(h) ? 1.0 : exp(x[h]))
        end
    elseif isnothing(rows)
        @inbounds for column in eachindex(indices)
            value += design[i, column] * x[indices[column]]
        end
    else
        @inbounds for p in nzrange(rows, i)
            value += nonzeros(rows)[p] * x[indices[rowvals(rows)[p]]]
        end
    end
    return value
end


function _add_subsampling_predictor!(out, ctx, i, k, value)
    design = ctx.predictor_designs[k]
    indices = ctx.predictor_indices[k]
    rows = ctx.sparse_rows[k]
    if isnothing(rows)
        @inbounds for column in eachindex(indices)
            out[indices[column]] += design[i, column] * value
        end
    else
        @inbounds for p in nzrange(rows, i)
            out[indices[rowvals(rows)[p]]] += nonzeros(rows)[p] * value
        end
    end
    return out
end

function _subsampling_growth_envelope(weights_by_observation, growth, anchor)
    N = length(growth)
    positive = findall(i -> growth[i] > 0 && weights_by_observation[i] > 0, 1:N)
    if isempty(positive)
        return TrajectoryResidualEnvelope(reshape(weights_by_observation, 1, N), anchor)
    end
    n_bins = min(16, max(1, ceil(Int, sqrt(length(positive)))))
    order = sort(positive; by=i -> growth[i])
    cumulative_weight = cumsum(weights_by_observation[order])
    total_weight = cumulative_weight[end]
    edges = Float64[]
    for target in range(total_weight / n_bins, total_weight; length=n_bins)
        index = searchsortedfirst(cumulative_weight, target)
        push!(edges, growth[order[min(index, length(order))]])
    end
    edges[end] = growth[order[end]]
    unique!(edges)
    weights = zeros(length(edges), N)
    for i in 1:N
        bin = searchsortedfirst(edges, growth[i])
        bin = min(max(bin, 1), length(edges))
        weights[bin, i] = weights_by_observation[i]
    end
    return TrajectoryResidualEnvelope(weights, anchor; growth_rates=edges)
end

function _subsampling_family_envelope(ctx::SubsamplingBridgeStanContext{F},
        anchor=ctx.anchor, anchor_predictors=ctx.anchor_predictors) where {F}
    designs = ctx.predictor_designs
    N, K = ctx.N, length(designs)
    weights = zeros(N)
    growth = zeros(N)
    hcv_remainder_weights = ctx.use_hcv ? zeros(N) : nothing
    for i in 1:N
        Bnorm = ctx.predictor_operator_norms[i]
        multiplier = ctx.observation_multipliers[i]
        if F in (:bernoulli, :binomial, :independent_bernoulli)
            weights[i] = multiplier * Bnorm^2 / 4
            ctx.use_hcv && (hcv_remainder_weights[i] =
                multiplier * Bnorm^3 / (12sqrt(3.0)))
        elseif F in (:categorical, :multinomial)
            weights[i] = multiplier * Bnorm^2 / 2
        elseif F === :poisson
            ηa = anchor_predictors[i, 1]
            weights[i] = multiplier * exp(ηa) * Bnorm^2
            growth[i] = Bnorm
        elseif F === :gaussian && K == 1
            isempty(ctx.known_se) && throw(ArgumentError(
                "fixed-scale Gaussian subsampling sampling requires known standard errors"))
            weights[i] = multiplier * Bnorm^2 / ctx.known_se[i]^2
        elseif F === :gaussian && K == 2
            μa = anchor_predictors[i, 1]
            sa = anchor_predictors[i, 2]
            q0 = abs(ctx.response[i, 1] - μa) + 1
            coefficient = 0.5 + exp(-2sa) *
                (1 + 2sqrt(2.0) * q0 + 2.5q0^2)
            weights[i] = multiplier * Bnorm^2 * coefficient
            bμ = norm(@view designs[1][i, :])
            bs = norm(@view designs[2][i, :])
            growth[i] = 2 * (bμ + bs)
        else
            throw(ArgumentError("no subsampling family envelope for $(F) with $K predictors"))
        end
    end
    ctx.use_hcv && return PDMPSamplers.DampedHCVResidualEnvelope(
        weights, hcv_remainder_weights, anchor; damping=ctx.hcv_damping)
    return _subsampling_growth_envelope(weights, growth, anchor)
end

function _subsampling_likelihood_hessian(ctx::SubsamplingBridgeStanContext,
        anchor_kernels::AbstractMatrix)
    rows = only(ctx.sparse_rows)
    if !isnothing(rows)
        # Scatter into unconstrained coordinate order without a dense d × d temporary.
        idx = only(ctx.predictor_indices)
        # Indexed rows already use the full coordinate system. Compact
        # designs have sorted unique indices, so remapping preserves CSC order.
        Xt = if length(idx) == ctx.d
            rows
        else
            SparseMatrixCSC(ctx.d, ctx.N, copy(rows.colptr), idx[rowvals(rows)], copy(nonzeros(rows)))
        end
        p = view(anchor_kernels,:,1)
        w = @. ctx.observation_multipliers*p*(1-p)
        return Xt * (Diagonal(w) * transpose(Xt))
    end
    hessian = zeros(ctx.d, ctx.d)
    design = only(ctx.predictor_designs)
    indices = only(ctx.predictor_indices)
    @inbounds for i in 1:ctx.N
        p = anchor_kernels[i, 1]
        coefficient = ctx.observation_multipliers[i] * p * (1 - p)
        for column in eachindex(indices), row in eachindex(indices)
            hessian[indices[row], indices[column]] += coefficient *
                design[i, row] * design[i, column]
        end
    end
    return hessian
end

# The brms eligibility check proves that z coordinates are independent
# standard normals under the prior. Recover all remaining prior columns
# by HVP, without assuming independent population coefficients.
function _indexed_laplace_reference(ctx)
    names = BridgeStan.param_unc_names(ctx.sm_prior)
    grouped = occursin.(r"^z_[0-9]+[.]1[.][0-9]+$", names)
    any(grouped) || throw(ArgumentError("Indexed model has no standardized group coordinates"))
    function derivatives(x)
        lp,g = BridgeStan.log_density_gradient(ctx.sm_full,x)
        _fill_subsampling_anchor_cache!(ctx,x,ctx.anchor_predictors,ctx.anchor_kernel_values)
        likelihood = _subsampling_likelihood_hessian(ctx,ctx.anchor_kernel_values)
        if !isnothing(ctx.logsd)
            likelihood = _group_curvature(ctx,x,ctx.anchor_kernel_values,likelihood)
        end
        ids = findall(grouped)
        rows,cols,values = copy(ids),copy(ids),fill(-1.,length(ids))
        unit,product = zeros(ctx.d),zeros(ctx.d)
        for j in findall(!,grouped)
            unit[j] = 1.
            BridgeStan.log_density_hessian_vector_product!(ctx.sm_prior,x,unit,product)
            unit[j] = 0.
            for i in eachindex(product)
                iszero(product[i]) && continue
                push!(rows,i); push!(cols,j); push!(values,product[i])
            end
        end
        return lp,g,sparse(rows,cols,values,ctx.d,ctx.d)-likelihood
    end
    # Scale the optimizer by predictor column information. The unit ridge
    # stabilizes unobserved columns and does not enter the target or its Hessian.
    design = only(ctx.sparse_rows)
    scale = ones(ctx.d)
    for i in 1:ctx.N, p in nzrange(design,i)
        scale[rowvals(design)[p]] += ctx.observation_multipliers[i]*abs2(nonzeros(design)[p])/4
    end
    PDMPSamplers.laplace_reference(zeros(ctx.d);mode_preconditioner=Diagonal(scale),
        maxiter=isnothing(ctx.logsd) ? 200 : 1000,
        logdensity_gradient=x->BridgeStan.log_density_gradient(ctx.sm_full,x),
        logdensity_hessian=derivatives)
end

function _prepare_subsampling_anchor(ctx::SubsamplingBridgeStanContext,
        anchor::AbstractVector; count_preparation::Bool=true)
    length(anchor) == ctx.d || throw(DimensionMismatch(
        "subsampling anchor has the wrong dimension"))
    requested = similar(ctx.anchor)
    copyto!(requested, anchor)
    K = length(ctx.predictor_designs)
    predictors = zeros(ctx.N, K)
    kernels = zeros(ctx.N, K)
    _fill_subsampling_anchor_cache!(ctx, requested, predictors, kernels)
    likelihood_hessian = ctx.use_hcv ? _subsampling_likelihood_hessian(ctx, kernels) : nothing
    if ctx.use_hcv && !isnothing(ctx.logsd)
        likelihood_hessian = _group_curvature(ctx, requested, kernels, likelihood_hessian)
    end
    full_anchor = zeros(ctx.d)
    prior_anchor = zeros(ctx.d)
    lock(_BRIDGESTAN_CALL_LOCK) do
        BridgeStan.log_density_gradient!(ctx.sm_full, requested, full_anchor)
    end
    ctx.calls.full_gradient += 1
    full_anchor .*= -1
    lock(_BRIDGESTAN_CALL_LOCK) do
        BridgeStan.log_density_gradient!(ctx.sm_prior, requested, prior_anchor)
    end
    ctx.calls.prior_gradient += 1
    envelope = if !isnothing(ctx.logsd)
        _column_envelope(ctx, requested, predictors, kernels, ctx.logsd)
    elseif ctx.design_bound && ctx isa Union{SubsamplingBridgeStanContext{:bernoulli},SubsamplingBridgeStanContext{:binomial}} &&
            !isnothing(only(ctx.sparse_rows))
        ctx.column_bound ? _column_envelope(ctx, requested, predictors, kernels) :
            _design_envelope(ctx, requested, predictors, kernels)
    else
        _subsampling_family_envelope(ctx, requested, predictors)
    end
    count_preparation && (ctx.calls.anchor_preparations += 1)
    return SubsamplingBridgeAnchorState(requested, predictors, kernels,
        full_anchor, prior_anchor, envelope, likelihood_hessian)
end

function _anchor_state_from_context(ctx::SubsamplingBridgeStanContext)
    return SubsamplingBridgeAnchorState(ctx.anchor, ctx.anchor_predictors,
        ctx.anchor_kernel_values, ctx.full_anchor, ctx.prior_anchor,
        ctx.anchor_envelope, ctx.likelihood_hessian)
end

function _install_subsampling_anchor_state!(ctx::SubsamplingBridgeStanContext,
        state::SubsamplingBridgeAnchorState)
    ctx.anchor = state.anchor
    ctx.anchor_predictors = state.anchor_predictors
    ctx.anchor_kernel_values = state.anchor_kernel_values
    ctx.anchor_envelope = state.envelope
    ctx.likelihood_hessian = state.likelihood_hessian
    ctx.full_anchor = state.full_anchor
    ctx.prior_anchor = state.prior_anchor
    return ctx
end

@inline function _subsampling_anchor_distance2(x::AbstractVector,
        state::SubsamplingBridgeAnchorState)
    distance = zero(eltype(x))
    @inbounds for j in eachindex(x, state.anchor)
        delta = x[j] - state.anchor[j]
        distance += delta * delta
    end
    return distance
end

function _active_subsampling_anchor(manager::SubsamplingBridgeAnchorManager)
    1 <= manager.active_idx <= length(manager.entries) || throw(ArgumentError(
        "subsampling anchor bank has no active entry"))
    return manager.entries[manager.active_idx]
end

function _insert_subsampling_anchor!(manager::SubsamplingBridgeAnchorManager,
        state::SubsamplingBridgeAnchorState)
    idx = if length(manager.entries) < manager.capacity
        push!(manager.entries, SubsamplingBridgeAnchorEntry(state, 0))
        length(manager.entries)
    else
        ages = map(entry -> entry.age, manager.entries)
        replace_idx = argmax(ages)
        manager.entries[replace_idx] = SubsamplingBridgeAnchorEntry(state, 0)
        replace_idx
    end
    iszero(manager.active_idx) && (manager.active_idx = idx)
    return idx
end

function _activate_subsampling_anchor!(manager::SubsamplingBridgeAnchorManager,
        requested::AbstractVector)
    state = _active_subsampling_anchor(manager).state
    state.anchor == requested || throw(ArgumentError(
        "active subsampling bank entry does not match the requested anchor"))
    ctx = manager.ctx
    # Every operation below is an assignment of already validated, prepared
    # state. No full gradient, observation scan, or envelope construction is
    # performed when an existing bank entry is selected.
    _install_subsampling_anchor_state!(ctx, state)
    ctx.calls.anchor_activations += 1
    return state.envelope
end

function _new_subsampling_anchor_manager(ctx::SubsamplingBridgeStanContext,
        capacity::Integer)
    capacity >= 1 || throw(ArgumentError("subsampling anchor-bank capacity must be positive"))
    manager = SubsamplingBridgeAnchorManager(ctx, SubsamplingBridgeAnchorEntry[], 0,
        Int(capacity), zeros(ctx.d), 0)
    _insert_subsampling_anchor!(manager, _anchor_state_from_context(ctx))
    return manager
end

function _select_subsampling_anchor!(manager::SubsamplingBridgeAnchorManager,
        cv::SubsampledControlVariate, x::AbstractVector; phase::Symbol=:unknown)
    previous = manager.active_idx
    best_idx = 1
    best_distance = Inf
    @inbounds for idx in eachindex(manager.entries)
        entry = manager.entries[idx]
        entry.age += 1
        distance = _subsampling_anchor_distance2(x, entry.state)
        if distance < best_distance
            best_distance = distance
            best_idx = idx
        end
    end
    manager.entries[best_idx].age = 0
    manager.active_idx = best_idx
    if best_idx != previous
        PDMPSamplers.refresh_anchor!(cv,
            manager.entries[best_idx].state.anchor)
        phase === :main && (manager.main_activations += 1)
    end
    return nothing
end

function _add_subsampling_anchor!(manager::SubsamplingBridgeAnchorManager,
        cv::SubsampledControlVariate, trace)
    Statistics.mean!(manager.proposal, trace)
    prepared = _prepare_subsampling_anchor(manager.ctx, manager.proposal)
    return _store_prepared_subsampling_anchor!(manager, cv, prepared)
end

function _store_prepared_subsampling_anchor!(manager::SubsamplingBridgeAnchorManager,
        cv::SubsampledControlVariate, prepared::SubsamplingBridgeAnchorState)
    previous = manager.active_idx
    idx = _insert_subsampling_anchor!(manager, prepared)
    # If LRU replacement overwrote the active slot, immediately switch all
    # subsampling state to the replacement. Otherwise selection occurs at the next
    # event boundary.
    if idx == previous
        manager.active_idx = idx
        PDMPSamplers.refresh_anchor!(cv, prepared.anchor)
    end
    return idx
end

@inline function _base_gradient!(out, ctx)
    @. out = ctx.full_anchor + ctx.prior_x + ctx.prior_anchor
    return out
end

@inline function _hcv_denominator!(ctx, x)
    displacement = ctx.hcv_displacement
    @. displacement = x - ctx.anchor
    return ctx.hcv_damping + dot(displacement, displacement)
end

function _build_subsampling_bss_model(ctx::SubsamplingBridgeStanContext{F};
        curvature_backend::String="exact", anchor_capacity::Integer=0, affine_prior=false, split_prior=false) where {F}
    designs = ctx.predictor_designs
    N, d, K = ctx.N, ctx.d, length(designs)
    d == length(ctx.anchor) || throw(DimensionMismatch("likelihood design column count must equal the unconstrained dimension"))
    envelope = ctx.anchor_envelope
    envelope isa PDMPSamplers.AbstractResidualEnvelope || throw(ArgumentError(
        "subsampling context has no prepared initial envelope"))
    manager = anchor_capacity > 0 ?
        _new_subsampling_anchor_manager(ctx, anchor_capacity) : nothing

    # The package bridge caches Stan symbols and output refs. Both methods
    # return derivatives of the negative log density.
    prior_model = PDMPModel(ctx.sm_prior; hvp=true)
    function deterministic_gradient!(out, x)
        lock(_BRIDGESTAN_CALL_LOCK) do
            PDMPSamplers.compute_gradient!(prior_model.grad, x, ctx.prior_x)
        end
        ctx.calls.prior_gradient += 1
        _base_gradient!(out, ctx)
        if ctx.use_hcv
            likelihood_hessian = something(ctx.likelihood_hessian)
            α = ctx.hcv_damping / _hcv_denominator!(ctx, x)
            mul!(ctx.hcv_product, likelihood_hessian, ctx.hcv_displacement)
            @. out += α * ctx.hcv_product
        end
        return out
    end

    function deterministic_hvp!(out, x, v)
        lock(_BRIDGESTAN_CALL_LOCK) do
            copyto!(out,prior_model.hvp(x,v))
        end
        ctx.calls.prior_hvp += 1
        if ctx.use_hcv
            likelihood_hessian = something(ctx.likelihood_hessian)
            denominator = _hcv_denominator!(ctx, x)
            displacement = ctx.hcv_displacement
            α = ctx.hcv_damping / denominator
            derivative_α = -2 * ctx.hcv_damping * dot(displacement, v) /
                denominator^2
            mul!(ctx.hcv_product, likelihood_hessian, displacement)
            mul!(ctx.hcv_direction_product, likelihood_hessian, v)
            @. out += α * ctx.hcv_direction_product + derivative_α * ctx.hcv_product
        end
        return out
    end

    function residual_oracle!(out, x, subset, anchor)
        fill!(out, 0.0)
        α = 0.0
        if ctx.use_hcv
            α = ctx.hcv_damping / _hcv_denominator!(ctx, x)
        end
        @inbounds for i in subset
            multiplier = ctx.observation_multipliers[i]
            if F in (:bernoulli, :binomial, :independent_bernoulli)
                predictors = F === :independent_bernoulli ? (1:K) : (1:1)
                for k in predictors
                    eta = _subsampling_eta(ctx, i, k, x)
                    if !isnothing(ctx.logsd)
                        _group_residual!(out,ctx,i,x,anchor,LogExpFunctions.logistic(eta),α)
                        continue
                    end
                    Δη = multiplier * (LogExpFunctions.logistic(eta) -
                        ctx.anchor_kernel_values[i, k])
                    if ctx.use_hcv
                        predictor_delta = eta - ctx.anchor_predictors[i, k]
                        p_anchor = ctx.anchor_kernel_values[i, k]
                        Δη -= α * multiplier * p_anchor * (1 - p_anchor) *
                            predictor_delta
                    end
                    _add_subsampling_predictor!(out, ctx, i, k, Δη)
                end
            elseif F === :poisson
                Δη = multiplier * (exp(_subsampling_eta(ctx, i, 1, x)) -
                    ctx.anchor_kernel_values[i, 1])
                _add_subsampling_predictor!(out, ctx, i, 1, Δη)
            elseif F === :gaussian && K == 1
                Δη = multiplier * (_subsampling_eta(ctx, i, 1, x) -
                    ctx.anchor_predictors[i, 1]) / ctx.known_se[i]^2
                _add_subsampling_predictor!(out, ctx, i, 1, Δη)
            elseif F === :gaussian && K == 2
                μx = _subsampling_eta(ctx, i, 1, x); sx = _subsampling_eta(ctx, i, 2, x)
                μa = ctx.anchor_predictors[i, 1]; sa = ctx.anchor_predictors[i, 2]
                qx = ctx.response[i, 1] - μx; qa = ctx.response[i, 1] - μa
                se2 = isempty(ctx.known_se) ? 0.0 : ctx.known_se[i]^2
                ex = exp(2sx); ea = exp(2sa)
                vx = ex + se2; va = ea + se2
                Δμ = multiplier * ((μx - ctx.response[i, 1]) / vx -
                    (μa - ctx.response[i, 1]) / va)
                Δs = multiplier * ((ex / vx) * (1 - qx^2 / vx) -
                    (ea / va) * (1 - qa^2 / va))
                _add_subsampling_predictor!(out, ctx, i, 1, Δμ)
                _add_subsampling_predictor!(out, ctx, i, 2, Δs)
            elseif F in (:categorical, :multinomial)
                predictor_buffer = ctx.predictor_buffer
                for k in 1:K
                    predictor_buffer[k] = _subsampling_eta(ctx, i, k, x)
                end
                _reference_category_softmax!(predictor_buffer, predictor_buffer)
                for k in 1:K
                    Δp = multiplier * (
                        predictor_buffer[k] - ctx.anchor_kernel_values[i, k])
                    _add_subsampling_predictor!(out, ctx, i, k, Δp)
                end
            end
        end
        ctx.calls.analytic_residual += 1
        return out
    end

    refresh_callback = manager === nothing ? nothing :
        (anchor -> _activate_subsampling_anchor!(manager, anchor))
    gradient = affine_prior ? AffinePriorGrid(deterministic_gradient!,ctx) :
        split_prior ? SplitPrior(deterministic_gradient!,ctx,prior_model,curvature_backend=="finite_difference") : deterministic_gradient!
    cv = SubsampledControlVariate(gradient, residual_oracle!, envelope,
        ctx.anchor, ctx.m;
        deterministic_hvp! = curvature_backend == "finite_difference" ? nothing : deterministic_hvp!,
        refresh_anchor! = refresh_callback)
    model = PDMPModel(d, cv)
    if manager === nothing
        return model
    end
    adapter = PDMPSamplers.SubsamplingAnchorBankAdapter(
        (grad, state, flow, phase, stats, event_type) ->
            _select_subsampling_anchor!(manager, grad, state.ξ.x; phase),
        (grad, trace) -> _add_subsampling_anchor!(manager, grad, trace),
        (grad, state, flow, trace_mgr, stats) -> false,
        (grad, state, flow, phase, stats) -> Inf,
        Inf, 0.0, false)
    return model, adapter, manager
end

function _subsampling_call_counts(ctx::SubsamplingBridgeStanContext,
        manager::Union{Nothing,SubsamplingBridgeAnchorManager}=nothing)
    return Dict(
        "analytic_residual_calls" => ctx.calls.analytic_residual,
        "prior_gradient_calls" => ctx.calls.prior_gradient,
        "prior_hvp_calls" => ctx.calls.prior_hvp,
        "full_gradient_calls" => ctx.calls.full_gradient,
        "anchor_preparations" => ctx.calls.anchor_preparations,
        "anchor_activations" => ctx.calls.anchor_activations,
        "anchor_bank_entries" => manager === nothing ? 0 : length(manager.entries),
        "anchor_bank_bytes" => manager === nothing ? 0 : Base.summarysize(manager.entries),
        "anchor_main_activations" => manager === nothing ? 0 : manager.main_activations,
        "analytic_hcv" => ctx.use_hcv,
        "hcv_damping" => ctx.hcv_damping,
    )
end

function r_subsampling_family_closure_diagnostics(stan_file::String,
        data_full_file::String, data_prior_file::String, family_name,
        predictor_designs, predictor_indices, predictor_dimension::Integer,
        offsets, response, known_se, observation_multipliers,
        anchor, theta, use_hcv::Bool=false)
    designs = Matrix{Float64}[Matrix{Float64}(design)
        for design in _subsampling_collection_values(predictor_designs)]
    indices = Vector{Int}[_as_subsampling_predictor_indices(active)
        for active in _subsampling_collection_values(predictor_indices)]
    N = size(first(designs), 1)
    d = Int(predictor_dimension)
    anchor_vec = _subsampling_float_vector(anchor)
    theta_vec = _subsampling_float_vector(theta)
    ctx = _new_subsampling_bss_context(_compile_model(stan_file),
        data_full_file, data_prior_file, Symbol(family_name), designs, indices, d,
        Matrix{Float64}(offsets), Matrix{Float64}(response),
        _subsampling_float_vector(known_se), _subsampling_float_vector(observation_multipliers),
        N, 1, anchor_vec; use_hcv)
    model = _build_subsampling_bss_model(ctx)

    deterministic = zeros(d)
    residual = zeros(d)
    estimate = zeros(d)
    model.grad.deterministic_gradient!(deterministic, theta_vec)
    copyto!(estimate, deterministic)

    displacement = theta_vec - anchor_vec
    state = PDMPState(0.0,
        SkeletonPoint(copy(anchor_vec), copy(displacement)))
    flow = BouncyParticle(d, 0.0)
    PDMPSamplers.component_scales!(model.grad.envelope.scales,
        model.grad.envelope, state, flow, 1.0)
    max_bound_ratio = 0.0
    for i in 1:N
        model.grad.residual_oracle(residual, theta_vec, [i], anchor_vec)
        estimate .+= residual
        bound = PDMPSamplers.observation_residual_bound(model.grad.envelope,i)
        actual = abs(dot(displacement, residual))
        ratio = iszero(bound) ? (iszero(actual) ? 0.0 : Inf) : actual / bound
        max_bound_ratio = max(max_bound_ratio, ratio)
    end

    full = zeros(d)
    lock(_BRIDGESTAN_CALL_LOCK) do
        BridgeStan.log_density_gradient!(ctx.sm_full, theta_vec, full)
    end
    full .*= -1
    return Dict(
        "closure_error" => maximum(abs, estimate - full),
        "max_bound_ratio" => max_bound_ratio,
        "analytic_residual_calls" => ctx.calls.analytic_residual,
    )
end
