# Both sparse logit envelopes certify the same trajectory, but aggregate
# the coordinate bounds differently. Keep the cached cell local to a chain.
mutable struct LogitCell
    left::Float64
    right::Float64
    max_first_order_weight::Float64
    max_hcv_weight::Float64
end
LogitCell() = LogitCell(Inf, -Inf, 0.0, 1.0)

@inline function _coordinate_bounds(state, dynamics, j, anchor, left, right)
    x, v = state.ξ.x[j], state.ξ.θ[j]
    if dynamics isa PDMPSamplers.AnyBoomerang && PDMPSamplers._coordinate_is_free(state, j)
        u = x - dynamics.μ[j]
        a = PDMPSamplers._harmonic_abs_max(dynamics.μ[j] - anchor, u, v, left, right)
        speed = PDMPSamplers._harmonic_abs_max(0.0, v, -u, left, right)
    else
        a = max(abs(x + left * v - anchor), abs(x + right * v - anchor))
        speed = abs(v)
    end
    return a, speed
end

# The predictor interval is symmetric about the anchor. Logistic symmetry
# lets a and -a share one bound. For fixed a and damping α the only interior
# extrema satisfy σ'(a+t) = α σ'(a).
function _logit_extrema(a, L, α)
    p = LogExpFunctions.logistic(a)
    c = α * p * (1 - p)
    hi = LogExpFunctions.logistic(a + L) - p - c * L
    lo = LogExpFunctions.logistic(a - L) - p + c * L
    bound = max(abs(hi), abs(lo))
    if c > 0
        q = (1 + sqrt(max(0.0, 1 - 4c))) / 2
        z = 2log(q) - log(c)
        abs(z - a) <= L && (bound = max(bound, abs(q - p - c * (z - a))))
        z + a <= L && (bound = max(bound, abs(1 - q - p + c * (z + a))))
    end
    return bound
end

function _logit_bin_bound(a, b, L, αlo, αhi)
    # Interpolate the signed remainder in the anchor predictor. Its second
    # derivative is bounded by (1+α)L/8 since |σ'''| ≤ 1/8. Convexity in α
    # makes the two damping endpoints sufficient.
    peak = max(
        _logit_extrema(a, L, αlo), _logit_extrema(b, L, αlo),
        _logit_extrema(a, L, αhi), _logit_extrema(b, L, αhi)
    )
    error = (1 + αhi) * L * (b - a)^2 / 64
    taylor = (1 - αlo) * L / 4 + αhi * L^2 / (12sqrt(3.0))
    return min(taylor, peak + error + 64eps(Float64) * (1 + L))
end

struct LogitBins
    norms::Matrix{Float64}
    lower::Vector{Float64}
    upper::Vector{Float64}
    speeds::Vector{Float64}
    membership::Vector{Int}
end

# Repeated row norms permit a bounded number of alias tables. Arbitrary
# continuous designs retain the separable polynomial certificate.
function _logit_bins(ctx, rows, indices, groups, k, predictors; width = 0.5)
    limit = 16
    norms = zeros(k, limit)
    lower, upper = fill(Inf, limit), zeros(limit)
    membership = zeros(Int, ctx.N)
    l = zeros(k)
    n = 0
    for i in 1:ctx.N
        fill!(l, 0.0)
        for p in nzrange(rows, i)
            l[groups[indices[rowvals(rows)[p]]]] += abs(nonzeros(rows)[p])
        end
        a = abs(predictors[i, 1])
        bin = 1
        while bin <= n
            if floor(a / width) == floor(lower[bin] / width) && l == view(norms, :, bin)
                break
            end
            bin += 1
        end
        if bin > n
            if bin > limit
                # A few tail predictors can exhaust the table budget. Retry
                # once with wider bins, then fall back for irregular designs.
                width == 1.0 && return nothing
                return _logit_bins(ctx, rows, indices, groups, k, predictors; width = 1.0)
            end
            norms[:, bin] .= l
            n = bin
        end
        lower[bin] = min(lower[bin], a)
        upper[bin] = max(upper[bin], a)
        membership[i] = bin
    end
    return LogitBins(norms[:, 1:n], lower[1:n], upper[1:n], zeros(k), membership)
end

# A change of norm for sparse affine predictors. No formula labels enter this
# construction. Group columns by their support size, capping the number of
# groups to keep the number of alias tables bounded.
struct DesignScales
    anchor::Vector{Float64}
    groups::Vector{Int}
    maxima::Vector{Float64}
    damping::Float64
    rows::SparseMatrixCSC{Float64, Int}
    indices::Vector{Int}
    offsets::Matrix{Float64}
    multipliers::Vector{Float64}
    predictors::Matrix{Float64}
    kernels::Matrix{Float64}
    cell::Vector{Float64}
    interval::LogitCell
    bins::Union{Nothing, LogitBins}
end
PDMPSamplers.trajectory_scale_anchor(s::DesignScales) = s.anchor

function _design_envelope(ctx, anchor, predictors, kernels; tighten = true)
    rows = only(ctx.sparse_rows)
    indices = only(ctx.predictor_indices)
    freq = zeros(Int, size(rows, 1))
    for j in rowvals(rows)
        freq[j] += 1
    end
    bins = [iszero(f) ? 0 : exponent(Float64(f)) for f in freq]
    levels = sort!(unique(bins))
    groups = zeros(Int, ctx.d)
    for (j, id) in enumerate(indices)
        groups[id] = 1 + (searchsortedfirst(levels, bins[j]) - 1) * min(4, length(levels)) ÷ length(levels)
    end
    k = maximum(groups)
    n = ctx.use_hcv ? k + k * (k + 1) ÷ 2 : k
    bins = tighten ? _logit_bins(ctx, rows, indices, groups, k, predictors) : nothing
    if !isnothing(bins)
        n = length(bins.lower)
    end
    weights = zeros(n, ctx.N)
    l = zeros(k)
    for i in 1:ctx.N
        if !isnothing(bins)
            weights[bins.membership[i], i] = ctx.observation_multipliers[i]
            continue
        end
        fill!(l, 0.0)
        for p in nzrange(rows, i)
            l[groups[indices[rowvals(rows)[p]]]] += abs(nonzeros(rows)[p])
        end
        a = ctx.observation_multipliers[i] * sum(l)
        for j in 1:k
            weights[j, i] = a * l[j] / 4
        end
        if ctx.use_hcv
            r = k
            for j in 1:k, h in 1:j
                r += 1
                weights[r, i] = a * l[j] * l[h] * (j == h ? 1 : 2) / (12sqrt(3.0))
            end
        end
    end
    s = DesignScales(
        anchor, groups, zeros(k), ctx.use_hcv ? ctx.hcv_damping : 0.0,
        rows, indices, ctx.offsets, ctx.observation_multipliers, predictors, kernels, zeros(n), LogitCell(), bins
    )
    return SeparableResidualEnvelope(weights, s; component_cell_scales! = s)
end

# For row i let L_ib be its absolute row sum within group b. Then
# |Δη_i| ≤ Σ L_ib max_b |Δ| and Σ |v_j X_ij| ≤ max |v| Σ L_ib.
# The HCV remainder is a convex combination of first- and second-order
# bounds. The damping depends on *all* coordinates, including prior-only ones.
function _design_scales!(out, s, state, flow, left, right)
    m = s.maxima
    fill!(m, 0.0)
    bins = s.bins
    isnothing(bins) || fill!(bins.speeds, 0.0)
    velocity = distance2 = nearest2 = 0.0
    dynamics = PDMPSamplers.underlying_flow(flow)
    for j in eachindex(s.anchor)
        a, speed = _coordinate_bounds(state, dynamics, j, s.anchor[j], left, right)
        distance2 += a * a
        # Reverse triangle inequality using a speed bound over the whole cell.
        nearest2 += max(0.0, a - speed * (right - left))^2
        b = s.groups[j]
        b == 0 && continue
        m[b] = max(m[b], a)
        velocity = max(velocity, speed)
        isnothing(bins) || (bins.speeds[b] = max(bins.speeds[b], speed))
    end
    if flow isa PDMPSamplers.PreconditionedDynamics
        velocity = PDMPSamplers.residual_rate_dual_cell_bound(flow, state, left, right)
        isnothing(bins) || fill!(bins.speeds, velocity)
    end
    damped = s.damping > 0
    β = damped ? distance2 / (s.damping + distance2) : 1.0
    if !isnothing(bins)
        αhi = damped ? s.damping / (s.damping + nearest2) : 0.0
        for i in eachindex(out)
            L = V = 0.0
            for j in eachindex(m)
                L += bins.norms[j, i] * m[j]
                V += bins.norms[j, i] * bins.speeds[j]
            end
            out[i] = V * _logit_bin_bound(bins.lower[i], bins.upper[i], L, 1 - β, αhi)
        end
        return β
    end
    for j in eachindex(m)
        out[j] = velocity * m[j] * β
    end
    if damped
        r = length(m)
        # α ≤ 1 even when the path crosses the anchor inside this cell.
        for j in eachindex(m), h in 1:j
            r += 1
            out[r] = velocity * m[j] * m[h]
        end
    end
    return β
end
function (s::DesignScales)(out, state, flow, t)
    _design_scales!(out, s, state, flow, t, t)
    return out
end
function (s::DesignScales)(out, state, flow, left, right)
    β = _design_scales!(out, s, state, flow, left, right)
    copyto!(s.cell, out)
    s.interval.left, s.interval.right, s.interval.max_first_order_weight = left, right, β
    return out
end

# The grid extends its certified prefix one cell at a time. Only reuse the
# last certificate while the proposed time lies inside that very cell.
if isdefined(PDMPSamplers, :grid_residual_screen)
    function PDMPSamplers.grid_residual_screen(e::SeparableResidualEnvelope{DesignScales}, state, flow, t)
        s = e.component_scales!
        if !(s.interval.left <= t <= s.interval.right) || flow isa PDMPSamplers.PreconditionedDynamics
            return PDMPSamplers.total_residual_bound(e, state, flow, t), false
        end
        copyto!(e.scales, s.cell)
        mass = PDMPSamplers.store_residual_masses!(e, e.scales)
        return mass, true
    end

    # Before constructing a dense candidate, bound the selected residual using
    # just the touched coordinates. Its magnitude is convex in the damping
    # coefficient, so its maximum is at one of the two interval endpoints.
    function PDMPSamplers.grid_mark_bound(
            e::SeparableResidualEnvelope{DesignScales},
            state, flow, t, subset, scale, D, M
        )
        s = e.component_scales!
        return _logit_mark_bound(s, state, flow, t, subset, scale, D, M, !isnothing(s.bins))
    end
    function _logit_mark_bound(s, state, flow, t, subset, scale, D, M, use_signed)
        X = s.rows
        harmonic = flow isa PDMPSamplers.AnyBoomerang
        sn, cs = harmonic ? sincos(t) : (0.0, 1.0)
        # For single-rate flows, sum signed contributions before taking the
        # positive part. Coordinate flips still need the absolute row sum.
        signed = use_signed && (harmonic || flow isa PDMPSamplers.BouncyParticle)
        total = at_one = at_min = 0.0
        @inbounds for i in subset
            eta = s.offsets[i, 1]
            speed = 0.0
            for p in nzrange(X, i)
                j = s.indices[rowvals(X)[p]]
                x, v = state.ξ.x[j], state.ξ.θ[j]
                if !PDMPSamplers._coordinate_is_free(state, j)
                    v = 0.0
                elseif harmonic
                    u = x - flow.μ[j]
                    x, v = flow.μ[j] + u * cs + v * sn, v * cs - u * sn
                else
                    x += t * v
                end
                a = nonzeros(X)[p]
                eta += a * x
                speed += signed ? a * v : abs(a * v)
            end
            prob = s.kernels[i, 1]
            r = LogExpFunctions.logistic(eta) - prob
            h = s.damping > 0 ? prob * (1 - prob) * (eta - s.predictors[i, 1]) : 0.0
            factor = speed * s.multipliers[i]
            if signed
                at_one += factor * (r - h)
                at_min += factor * (r - (1 - s.interval.max_first_order_weight) * h)
            else
                total += factor * max(abs(r - h), abs(r - (1 - s.interval.max_first_order_weight) * h))
            end
        end
        signed && (total = max(0.0, at_one, at_min))
        return min(M, D + scale * total + 64eps(Float64) * max(1.0, M))
    end
end

# Only one component contributes per observation in the binned case.
function PDMPSamplers.observation_residual_bound(e::SeparableResidualEnvelope{DesignScales}, i::Integer)
    bins = e.component_scales!.bins
    if isnothing(bins)
        return invoke(
            PDMPSamplers.observation_residual_bound,
            Tuple{SeparableResidualEnvelope, Integer}, e, i
        )
    end
    j = bins.membership[i]
    return e.weights[j, i] * e.scales[j]
end

function PDMPSamplers.instrumented_envelope(e::SeparableResidualEnvelope{DesignScales, DesignScales})
    s = e.component_scales!
    b = s.bins
    bins = isnothing(b) ? nothing : LogitBins(b.norms, b.lower, b.upper, copy(b.speeds), b.membership)
    owned = DesignScales(s.anchor, s.groups, copy(s.maxima), s.damping,
        s.rows, s.indices, s.offsets, s.multipliers, s.predictors, s.kernels,
        copy(s.cell), deepcopy(s.interval), bins)
    return SeparableResidualEnvelope(e.weights, owned, owned, e.totals, e.alias_tables,
        copy(e.scales), copy(e.cell_scales), copy(e.cumulative_masses))
end
