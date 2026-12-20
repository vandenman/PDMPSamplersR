# For L_i = sum_j |X_ij| and coordinate displacement bounds u_j,
# |Δη_i|² ≤ L_i sum_j |X_ij| u_j² by Cauchy-Schwarz. This gives
# separable observation weights without a dense d × N table.
const ColumnAlias = PDMPSamplers.AliasTables.AliasTable{UInt64, Int}

struct GroupGeometry
    logsd::Vector{Int}
    response::Matrix{Float64}
    work::Matrix{Float64}
end
_copy_geometry(::Nothing) = nothing
_copy_geometry(g::GroupGeometry) = GroupGeometry(g.logsd, g.response, similar(g.work))

struct ColumnEnvelope{G} <: PDMPSamplers.AbstractResidualEnvelope
    anchor::Vector{Float64}
    rows::SparseMatrixCSC{Float64, Int}
    indices::Vector{Int}
    offsets::Matrix{Float64}
    multipliers::Vector{Float64}
    predictors::Matrix{Float64}
    kernels::Matrix{Float64}
    damping::Float64
    weights::SparseMatrixCSC{Float64, Int}
    observations::Vector{Int}
    starts::Vector{Int}
    tables::Vector{Union{Nothing, ColumnAlias}}
    totals::Vector{Float64}
    scales::Vector{Float64}
    cell_scales::Vector{Float64}
    cumulative_masses::Vector{Float64}
    interval::LogitCell
    geometry::G
    speed::Vector{Float64}
end

function _column_envelope(ctx, anchor, predictors, kernels, logsd = nothing)
    rows = only(ctx.sparse_rows)
    indices = only(ctx.predictor_indices)
    issorted(indices) && allunique(indices) || throw(ArgumentError("Column coordinates must be sorted and unique"))
    n = size(rows, 2)
    linear = copy(rows)
    grouped = !isnothing(logsd)
    if grouped && indices != Base.OneTo(ctx.d)
        throw(ArgumentError("Grouped logit columns must cover all coordinates in parameter order"))
    end
    second = ctx.use_hcv || grouped ? copy(rows) : nothing
    cubic = grouped && ctx.use_hcv ? copy(rows) : nothing
    for i in 1:n
        L = sum(abs, view(nonzeros(rows), nzrange(rows, i)))
        for p in nzrange(rows, i)
            a = abs(nonzeros(rows)[p]) * ctx.observation_multipliers[i] * L
            nonzeros(linear)[p] = grouped ? a / 8 : a / 4
            if grouped
                ctx.use_hcv && (nonzeros(cubic)[p] = a * L / (12sqrt(3.0)))
                nonzeros(second)[p] = abs(nonzeros(rows)[p]) * ctx.observation_multipliers[i]
            elseif ctx.use_hcv
                nonzeros(second)[p] = a * L / (12sqrt(3.0))
            end
        end
    end
    weights = !isnothing(cubic) ? [linear;second;cubic] : isnothing(second) ? linear : [linear;second]
    dropzeros!(weights)
    all(isfinite, nonzeros(weights)) || throw(ArgumentError("nonfinite column weights"))
    by_column = sparse(transpose(weights))
    nc = size(weights, 1)
    totals = zeros(nc)
    tables = Vector{Union{Nothing, ColumnAlias}}(nothing, nc)
    for j in 1:nc
        w = view(nonzeros(by_column), nzrange(by_column, j))
        totals[j] = sum(w)
        isempty(w) || (tables[j] = PDMPSamplers.AliasTables.AliasTable(w))
    end
    return ColumnEnvelope(
        anchor, rows, indices, ctx.offsets, ctx.observation_multipliers, predictors,
        kernels, ctx.use_hcv ? ctx.hcv_damping : 0.0, weights, rowvals(by_column), by_column.colptr,
        tables, totals, zeros(nc), zeros(nc), zeros(nc), LogitCell(), grouped ? GroupGeometry(logsd, ctx.response, zeros(length(indices), 3)) : nothing, zeros(length(indices))
    )
end

PDMPSamplers.trajectory_scale_anchor(e::ColumnEnvelope) = e.anchor
PDMPSamplers.n_observations(e::ColumnEnvelope) = size(e.weights, 2)
function PDMPSamplers.draw_distinguished(rng, e::ColumnEnvelope, j)
    p = rand(rng, something(e.tables[j]))
    return e.observations[e.starts[j] + p - 1]
end
function PDMPSamplers.observation_residual_bound(e::ColumnEnvelope, i::Integer)
    a = 0.0
    W = e.weights
    @inbounds for p in nzrange(W, i)
        a += nonzeros(W)[p] * e.scales[rowvals(W)[p]]
    end
    return a
end

function _column_scales!(out, e, state, flow, left, right)
    length(out) == length(e.totals) || throw(DimensionMismatch("invalid number of column scales"))
    dyn = PDMPSamplers.underlying_flow(flow)
    velocity = far2 = near2 = 0.0
    k = length(e.indices)
    # Predictor indices are sorted unique. Damping includes prior-only coordinates.
    a2 = v2 = a3 = v3 = old1 = old2 = 0.0
    col = 1
    @inbounds for j in eachindex(e.anchor)
        a, speed = _coordinate_bounds(state, dyn, j, e.anchor[j], left, right)
        far2 += a * a
        near2 += max(0.0, a - speed * (right - left))^2
        if col <= k && e.indices[col] == j
            velocity = max(velocity, speed)
            out[col] = a
            e.speed[col] = speed
            weight = e.totals[col]
            a2 += weight * a^2
            v2 += weight * speed^2
            old1 += weight * a
            if e.damping > 0
                weight = e.totals[k + col]
                a3 += weight * a^3
                v3 += weight * speed^3
                old2 += weight * a^2
            end
            col += 1
        end
    end
    if flow isa PDMPSamplers.PreconditionedDynamics
        velocity = PDMPSamplers.residual_rate_dual_cell_bound(flow, state, left, right)
    end
    β = e.damping > 0 ? far2 / (e.damping + far2) : 1.0
    α = e.damping > 0 ? e.damping / (e.damping + near2) : 0.0
    # Each row has its own velocity. Weighted Young bounds for D V
    # and D² V avoid charging every row the fastest coordinate.
    # Choose the lower *total* mass for each term, never columnwise.
    local_speed = !(flow isa PDMPSamplers.PreconditionedDynamics)
    κ = a2 > 0 && v2 > 0 ? sqrt(a2) / sqrt(v2) : 1.0
    τ = a3 > 0 && v3 > 0 ? cbrt(a3) / cbrt(v3) : 1.0
    first_local = local_speed && (a2 / κ + κ * v2) / 2 < velocity * old1
    second_local = local_speed && (2a3 / τ + τ^2 * v3) / 3 < velocity * old2
    @inbounds for j in 1:k
        a, v = out[j], e.speed[j]
        e.damping > 0 && (out[k + j] = α * (second_local ? (2a^3 / τ + τ^2 * v^3) / 3 : velocity * a^2))
        out[j] = β * (first_local ? (a^2 / κ + κ * v^2) / 2 : velocity * a)
    end
    return β
end

function PDMPSamplers.component_scales!(out, e::ColumnEnvelope, state, flow, t)
    _column_scales!(out, e, state, flow, t, t)
    e.interval.left = Inf
    return PDMPSamplers._validate_component_scales(out, e.totals, "column")
end
function PDMPSamplers.component_cell_scales!(out, e::ColumnEnvelope, state, flow, left, right)
    β = _column_scales!(out, e, state, flow, left, right)
    PDMPSamplers._validate_component_scales(out, e.totals, "column cell")
    out === e.scales || copyto!(e.scales, out)
    PDMPSamplers.store_residual_masses!(e, out)
    e.interval.left, e.interval.right, e.interval.max_first_order_weight = left, right, β
    return out
end

if isdefined(PDMPSamplers, :grid_residual_screen)
    function PDMPSamplers.grid_residual_screen(e::ColumnEnvelope, state, flow, t)
        if !(e.interval.left <= t <= e.interval.right) || flow isa PDMPSamplers.PreconditionedDynamics
            return PDMPSamplers.total_residual_bound(e, state, flow, t), false
        end
        return last(e.cumulative_masses), true
    end
    PDMPSamplers.grid_mark_bound(e::ColumnEnvelope, state, flow, t, subset, scale, D, M) =
        _logit_mark_bound(e, state, flow, t, subset, scale, D, M, true)
end
# The closed-cell implementation above includes harmonic interior extrema.
PDMPSamplers.validate_subsampling_grid_envelope(
    ::PDMPSamplers.AnyBoomerang,
    ::ColumnEnvelope
) = nothing

function PDMPSamplers.instrumented_envelope(e::ColumnEnvelope)
    return ColumnEnvelope(
        e.anchor, e.rows, e.indices, e.offsets, e.multipliers,
        e.predictors, e.kernels, e.damping, e.weights, e.observations, e.starts,
        e.tables, e.totals, copy(e.scales), copy(e.cell_scales),
        copy(e.cumulative_masses), deepcopy(e.interval), _copy_geometry(e.geometry), similar(e.speed)
    )
end
