# A standardized group effect contributes f=exp(u)z. Row indices are
# unconstrained coordinates, including each shared log scale.
const GroupColumnEnvelope = ColumnEnvelope{GroupGeometry}

# D, J, C bound displacement, velocity-weighted absolute Jacobian and its
# change. T bounds the linearized displacement. R and E are the Taylor
# remainders for f and its Jacobian.
@inline function _group_column(e, state, dyn, j, left, right, a, v)
    h = e.geometry.logsd[j]
    iszero(h) && return a, v, 0.0, a, 0.0, 0.0
    b, speed = _coordinate_bounds(state, dyn, h, e.anchor[h], left, right)
    z = abs(e.anchor[j])
    s = exp(e.anchor[h])
    upper = exp(e.anchor[h] + b)
    ds = s * expm1(b)
    # exp(b)-1-b <= exp(b)b²/2. Use the latter near zero to avoid cancellation.
    rest = b < 1.0e-4 ? upper * b^2 / 2 : s * (expm1(b) - b)
    diff = upper * a + ds * z
    R = ds * a + rest * z
    return diff, upper * (v + (z + a) * speed), ds * v + diff * speed, s * (a + z * b), R, rest * v + R * speed
end

function _column_scales!(out, e::GroupColumnEnvelope, state, flow, left, right)
    length(out) == length(e.totals) || throw(DimensionMismatch("invalid number of column scales"))
    dyn = PDMPSamplers.underlying_flow(flow)
    k = length(e.indices)
    work = e.geometry.work
    hcv = e.damping > 0
    far = near = d2 = j2 = r2 = t2 = c2 = d3 = j3 = 0.0
    for j in 1:k
        a, v = _coordinate_bounds(state, dyn, j, e.anchor[j], left, right)
        far += a^2
        near += max(0.0, a - v * (right - left))^2
        D, J, C, T, R, E = _group_column(e, state, dyn, j, left, right, a, v)
        w = e.totals[j]
        d2 += w * D^2
        j2 += w * J^2
        out[j] = D
        out[k + j] = C
        e.speed[j] = J
        if hcv
            work[j, 1] = T
            work[j, 2] = R
            work[j, 3] = E
            r2 += w * R^2
            t2 += w * T^2
            c2 += w * C^2
            d3 += e.totals[2k + j] * D^3
            j3 += e.totals[2k + j] * J^3
        end
    end
    # For each row let D,J,... now denote sums weighted by |X_ij|.
    # First order costs DJ/4+C. After subtracting H_i Δx the remainder
    # costs (RJ+TC)/4 + D²J/(12√3) + E. Mix both using damping bounds.
    β = hcv ? far / (e.damping + far) : 1.0
    α = hcv ? e.damping / (e.damping + near) : 0.0
    e.interval.max_hcv_weight = α
    κ = _balance(d2, j2)
    ρ = _balance(r2, j2)
    σ = _balance(t2, c2)
    τ = d3 > 0 && j3 > 0 ? cbrt(d3) / cbrt(j3) : 0.0
    for j in 1:k
        D, J, C = out[j], e.speed[j], out[k + j]
        out[j] = β * _young(D, J, κ)
        if hcv
            out[j] += α * (_young(work[j, 2], J, ρ) + _young(work[j, 1], C, σ))
            out[k + j] = β * C + α * work[j, 3]
            out[2k + j] = iszero(τ) ? 0.0 : α * (2D^3 / τ + τ^2 * J^3) / 3
        end
    end
    return β
end
_balance(x, y) = x > 0 && y > 0 ? sqrt(x) / sqrt(y) : 0.0
_young(x, y, κ) = iszero(κ) ? 0.0 : x^2 / κ + κ * y^2

# The selected-row score is affine in the damping weight. Check its
# endpoints before transporting the full candidate or calling BridgeStan.
@inline function _group_point(state, flow, j, t, s, c)
    x, v = state.ξ.x[j], state.ξ.θ[j]
    PDMPSamplers._coordinate_is_free(state, j) || return x, 0.0
    if flow isa PDMPSamplers.AnyBoomerang
        u = x - flow.μ[j]
        return flow.μ[j] + u * c + v * s, v * c - u * s
    end
    return x + t * v, v
end

@inline function _group_score(current, initial, score, α, z, u, z0, u0)
    a = current * exp(u)
    b = exp(u0)
    dz = a - b * (initial + α * (score + initial * (u - u0)))
    du = dz * z0 + (a - α * b * initial) * (z - z0)
    return dz, du
end

function PDMPSamplers.grid_mark_bound(e::GroupColumnEnvelope, state, flow, t, subset, scale, D, M)
    X = e.rows
    sn, cs = flow isa PDMPSamplers.AnyBoomerang ? sincos(t) : (0.0, 1.0)
    signed = flow isa Union{PDMPSamplers.AnyBoomerang, PDMPSamplers.BouncyParticle}
    hi = e.interval.max_hcv_weight
    lo = 1 - e.interval.max_first_order_weight
    a = e.anchor
    low = high = 0.0
    for i in subset
        eta = e.offsets[i, 1]
        linear = 0.0
        for r in nzrange(X, i)
            j = rowvals(X)[r]
            h = e.geometry.logsd[j]
            w = nonzeros(X)[r]
            z, _ = _group_point(state, flow, j, t, sn, cs)
            if iszero(h)
                eta += w * z
                linear += w * (z - a[j])
            else
                u, _ = _group_point(state, flow, h, t, sn, cs)
                eta += w * z * exp(u)
                linear += w * exp(a[h]) * (z - a[j] + a[j] * (u - a[h]))
            end
        end
        y = e.geometry.response[i, 1]
        p0 = e.kernels[i, 1]
        current = LogExpFunctions.logistic(eta) - y
        initial = p0 - y
        score = p0 * (1 - p0) * linear
        for r in nzrange(X, i)
            j = rowvals(X)[r]
            h = e.geometry.logsd[j]
            w = nonzeros(X)[r] * e.multipliers[i]
            z, v = _group_point(state, flow, j, t, sn, cs)
            if iszero(h)
                x = w * v * (current - initial - lo * score)
                b = w * v * (current - initial - hi * score)
                low += signed ? x : abs(x)
                high += signed ? b : abs(b)
            else
                u, q = _group_point(state, flow, h, t, sn, cs)
                lz, lu = _group_score(current, initial, score, lo, z, u, a[j], a[h])
                hz, hu = _group_score(current, initial, score, hi, z, u, a[j], a[h])
                low += signed ? w * (v * lz + q * lu) : abs(w * v * lz) + abs(w * q * lu)
                high += signed ? w * (v * hz + q * hu) : abs(w * v * hz) + abs(w * q * hu)
            end
        end
    end
    return min(M, D + scale * max(0.0, low, high) + 64eps(Float64) * max(1.0, M))
end

function _group_residual!(out, ctx, i, x, anchor, p, α)
    X = something(ctx.sparse_rows[1])
    logsd = something(ctx.logsd)
    m = ctx.observation_multipliers[i]
    p0 = ctx.anchor_kernel_values[i, 1]
    current = m * (p - ctx.response[i, 1])
    initial = m * (p0 - ctx.response[i, 1])
    linear = 0.0
    if ctx.use_hcv
        for r in nzrange(X, i)
            j = rowvals(X)[r]
            h = logsd[j]
            dz = x[j] - anchor[j]
            linear += nonzeros(X)[r] * (iszero(h) ? dz : exp(anchor[h]) * (dz + anchor[j] * (x[h] - anchor[h])))
        end
    end
    score = m * p0 * (1 - p0) * linear
    for r in nzrange(X, i)
        j = rowvals(X)[r]
        h = logsd[j]
        w = nonzeros(X)[r]
        if iszero(h)
            out[j] += w * (current - initial - α * score)
        else
            dz, du = _group_score(current, initial, score, α, x[j], x[h], anchor[j], anchor[h])
            out[j] += w * dz
            out[h] += w * du
        end
    end
    return out
end

# Chain rule through exp(log_sd) * z, including the score-weighted second
# derivative of each transformed column. Used only during Laplace setup.
function _group_curvature(ctx, x, kernels, H)
    g = only(ctx.sparse_rows) * (ctx.observation_multipliers .* (view(kernels, :, 1) .- view(ctx.response, :, 1)))
    ids = findall(!iszero, ctx.logsd)
    h = ctx.logsd[ids]
    sd = exp.(x[h])
    diag = ones(ctx.d)
    diag[ids] = sd
    Jt = spdiagm(0 => diag) + sparse(h, ids, sd .* x[ids], ctx.d, ctx.d)
    cross = sd .* g[ids]
    second = sparse([ids;h;h], [h;ids;h], [cross;cross;cross .* x[ids]], ctx.d, ctx.d)
    return Jt * H * transpose(Jt) + second
end
