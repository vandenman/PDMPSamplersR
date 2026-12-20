# Enabled only after checking independent Gaussian priors in Stan's
# unconstrained coordinates. Actual candidate gradients still use BridgeStan.
mutable struct SparseMatch
    likelihood::Union{Nothing, SparseMatrixCSC{Float64, Int}}
    reference::Union{Nothing, SparseMatrixCSC{Float64, Int}}
    matched::Bool
end

struct AffinePriorGrid{F, C} <: Function
    gradient!::F
    ctx::C
    diagonal::Vector{Float64}
    base::NTuple{3, Vector{Float64}}
    product::NTuple{3, Vector{Float64}}
    offset::Vector{Float64}
    centered::Vector{Float64}
    precision::Vector{Float64}
    cache::SparseMatch
end
function AffinePriorGrid(f, ctx; diagonal = nothing)
    buffer() = zeros(ctx.d)
    if isnothing(diagonal)
        diagonal = buffer()
        lock(_BRIDGESTAN_CALL_LOCK) do
            BridgeStan.log_density_hessian_vector_product!(ctx.sm_prior, buffer(), ones(ctx.d), diagonal)
        end
        diagonal .*= -1
    end
    return AffinePriorGrid(f, ctx, diagonal, ntuple(_ -> buffer(), 3), ntuple(_ -> buffer(), 3), buffer(), buffer(), buffer(), SparseMatch(nothing, nothing, false))
end
(g::AffinePriorGrid)(out, x) = g.gradient!(out, x)

function _path_term!(g::G, i, r) where {G}
    a, h = g.base[i], g.product[i]
    @. a = g.diagonal * r
    if i == 1
        @. a += g.ctx.full_anchor
    end
    if g.ctx.use_hcv
        mul!(h, something(g.ctx.likelihood_hessian), r)
    end
    return nothing
end

struct LinearGrid{G}
    g::G
end

function _prepare_path(g::G, state, ::PDMPSamplers.ZigZag) where {G}
    @. g.offset = state.ξ.x - g.ctx.anchor
    _path_term!(g, 1, g.offset)
    _path_term!(g, 2, state.ξ.θ)
    return LinearGrid(g)
end

# Convex in time for fixed damping and in damping for fixed time.
function PDMPSamplers.deterministic_rate_cell_bound(
        grid::LinearGrid, state::PDMPSamplers.AbstractPDMPState, ::PDMPSamplers.ZigZag, left::Real, right::Real
    )
    g, v = grid.g, state.ξ.θ
    near2 = far2 = 0.0
    @inbounds for j in eachindex(v)
        a, b = g.offset[j] + left * v[j], g.offset[j] + right * v[j]
        near2 += signbit(a) == signbit(b) ? min(a * a, b * b) : 0.0
        far2 += max(a * a, b * b)
    end
    d = g.ctx.hcv_damping
    lo, hi = d / (d + far2), d / (d + near2)
    ll = lh = rl = rh = 0.0
    @inbounds for j in eachindex(v)
        l = v[j] * (g.base[1][j] + left * g.base[2][j])
        r = v[j] * (g.base[1][j] + right * g.base[2][j])
        a = v[j] * (g.product[1][j] + left * g.product[2][j])
        b = v[j] * (g.product[1][j] + right * g.product[2][j])
        ll += max(0.0, l + lo * a)
        lh += max(0.0, l + hi * a)
        rl += max(0.0, r + lo * b)
        rh += max(0.0, r + hi * b)
    end
    return max(ll, lh, rl, rh)
end

# Coefficients in the basis (1, cos t, sin t, cos 2t, sin 2t).
struct HarmonicGrid
    undamped::NTuple{5, Float64}
    correction::NTuple{5, Float64}
    distance::NTuple{5, Float64}
    damping::Float64
end
function _rate_coefficients(terms, u, v)
    a, b, c = terms
    vb, uc = dot(v, b), dot(u, c)
    return ((vb - uc) / 2, dot(v, a), -dot(u, a), (vb + uc) / 2, (dot(v, c) - dot(u, b)) / 2)
end

# SparsePrecision is fixed during mean adaptation. Installing a new anchor
# replaces H. Require exact agreement before skipping either precision product.
_matches_reference(g, flow) = false
function _matches_reference(g::G, flow::PDMPSamplers.SparseBoomerang) where {G}
    H = g.ctx.likelihood_hessian
    g.ctx.use_hcv && H isa SparseMatrixCSC || return false
    Q, cache = flow.Γ.Q, g.cache
    if cache.likelihood !== H || cache.reference !== Q
        cache.matched = _matches_sum(Q, H, g.diagonal)
        cache.likelihood, cache.reference = H, Q
    end
    return cache.matched
end
function _matches_sum(Q, H, d)
    Q.colptr == H.colptr && rowvals(Q) == rowvals(H) || return false
    for j in eachindex(d)
        diagonal = false
        for p in nzrange(Q, j)
            ondiag = rowvals(Q)[p] == j
            diagonal |= ondiag
            nonzeros(Q)[p] == nonzeros(H)[p] + (ondiag ? d[j] : 0.0) || return false
        end
        diagonal || return false
    end
    return true
end

function _prepare_path(g::G, state, flow::PDMPSamplers.AnyBoomerang) where {G}
    r, u, v = g.offset, g.centered, state.ξ.θ
    @. r = flow.μ - g.ctx.anchor
    @. u = state.ξ.x - flow.μ
    matched = _matches_reference(g, flow)
    for (i, w) in enumerate((r, u, v))
        if i != 1 && matched
            fill!(g.base[i], 0.0)
            mul!(g.product[i], something(g.ctx.likelihood_hessian), w)
            continue
        elseif i == 1 && all(iszero, r)
            copyto!(g.base[1], g.ctx.full_anchor)
            fill!(g.product[1], 0.0)
            continue
        end
        _path_term!(g, i, w)
        a, h = g.base[i], g.product[i]
        # Combine the undamped Hessian and reference before bounding.
        # The remaining correction has weight ||x-anchor||²/(d+||x-anchor||²).
        if i == 1
            @. a += h
        else
            PDMPSamplers._reference_mul!(g.precision, flow, w)
            @. a += h - g.precision
        end
    end
    uu, vv = dot(u, u), dot(v, v)
    distance = (dot(r, r) + (uu + vv) / 2, 2dot(r, u), 2dot(r, v), (uu - vv) / 2, dot(u, v))
    return HarmonicGrid(_rate_coefficients(g.base, u, v), _rate_coefficients(g.product, u, v), distance, g.ctx.hcv_damping)
end

# Taylor's theorem at the midpoint, using a uniform second derivative
# bound. Intersect with the global amplitude for long cells.
@inline function _trig_interval(p, s, c, h)
    a, b, d, e, f = p
    s2, c2 = 2s * c, c * c - s * s
    m = a + b * c + d * s + e * c2 + f * s2
    slope = d * c - b * s + 2 * (f * c2 - e * s2)
    first, second = hypot(b, d), hypot(e, f)
    radius = h * (abs(slope) + h * (first + 4second) / 2)
    pad = 32eps(Float64) * (1 + abs(a) + first + second)
    return max(a - first - second, m - radius) - pad, min(a + first + second, m + radius) + pad
end

function _signed_harmonic_upper(grid::HarmonicGrid, left, right)
    s, c = sincos((left + right) / 2)
    h = (right - left) / 2
    near, far = _trig_interval(grid.distance, s, c, h)
    bound = -Inf
    for r in (max(0.0, near), max(0.0, far))
        β = r / (grid.damping + r)
        p = ntuple(i -> grid.undamped[i] - β * grid.correction[i], 5)
        bound = max(bound, last(_trig_interval(p, s, c, h)))
    end
    return bound
end

const AffineGradient = Union{AffinePriorGrid, PDMPSamplers.WithStats{<:AffinePriorGrid}}
const AffineDynamics = Union{PDMPSamplers.ZigZag, PDMPSamplers.AnyBoomerang}
PDMPSamplers.has_direct_deterministic_rate_cell_bound(::Union{AffinePriorGrid, LinearGrid, HarmonicGrid}) = true
function PDMPSamplers.prepare_subsampling_grid(provider, g::G, state, flow::AffineDynamics) where {G <: AffineGradient}
    return _prepare_path(g isa AffinePriorGrid ? g : g.f, state, flow)
end
function PDMPSamplers.deterministic_rate_cell_bound(g::G, state::PDMPSamplers.AbstractPDMPState, flow::AffineDynamics, left::Real, right::Real) where {G <: AffineGradient}
    grid = PDMPSamplers.prepare_subsampling_grid(nothing, g, state, flow)
    return PDMPSamplers.deterministic_rate_cell_bound(grid, state, flow, left, right)
end


function PDMPSamplers.deterministic_rate_cell_bound(grid::HarmonicGrid, state::PDMPSamplers.AbstractPDMPState, ::PDMPSamplers.AnyBoomerang, left::Real, right::Real)
    return max(0.0, _signed_harmonic_upper(grid, left, right))
end

# For a general prior add and subtract a unit Gaussian. This removes
# standard-normal coordinates exactly and is an identity for any prior.
# Only the remainder uses the existing numerical tangent approximation.
struct SplitPrior{G, M, F} <: Function
    quadratic::G
    prior::M
    finite::F
    point::Vector{Float64}
    velocity::Vector{Float64}
    generation::Base.RefValue{UInt}
    last::Base.RefValue{NTuple{3, Float64}}
end
function SplitPrior(f, ctx, prior, finite)
    g = AffinePriorGrid(f, ctx; diagonal = ones(ctx.d))
    return SplitPrior(g, prior, Val(finite), zeros(ctx.d), zeros(ctx.d), Ref(UInt(0)), Ref((NaN, 0.0, 0.0)))
end
(g::SplitPrior)(out, x) = g.quadratic(out, x)
struct PriorPath{G, S}
    generation::UInt
    grid::HarmonicGrid
    g::G
    stats::S
end
const SplitGradient = Union{SplitPrior, PDMPSamplers.WithStats{<:SplitPrior}}
PDMPSamplers.has_direct_deterministic_rate_cell_bound(::PriorPath) = true
function PDMPSamplers.prepare_subsampling_grid(provider, gradient::G, state, flow::PDMPSamplers.AnyBoomerang) where {G <: SplitGradient}
    g = gradient isa SplitPrior ? gradient : gradient.f
    stats = gradient isa SplitPrior ? nothing : gradient.stats
    # Preparation overwrites the centered coordinates and invalidates older paths.
    g.generation[] += UInt(1)
    g.last[] = (NaN, 0.0, 0.0)
    return PriorPath(g.generation[], _prepare_path(g.quadratic, state, flow), g, stats)
end

function _prior_rate(path, state, flow, t, derivative)
    g = path.g
    ctx = g.quadratic.ctx
    x, v = g.point, g.velocity
    sn, cs = sincos(t)
    @. x = flow.μ + g.quadratic.centered * cs + state.ξ.θ * sn
    @. v = state.ξ.θ * cs - g.quadratic.centered * sn
    grad = ctx.prior_x
    slope = lock(_BRIDGESTAN_CALL_LOCK) do
        PDMPSamplers.compute_gradient!(g.prior.grad, x, grad)
        derivative ? dot(v, g.prior.hvp(x, v)) - dot(v, v) : 0.0
    end
    ctx.calls.prior_gradient += 1
    ctx.calls.prior_hvp += derivative
    if !isnothing(path.stats)
        PDMPSamplers._inc_counter_∇f_calls(path.stats)
        PDMPSamplers._inc_gradient_purpose!(path.stats, Val(:prior_gradient))
    end
    rate = 0.0
    @inbounds for j in eachindex(x)
        remainder = grad[j] + ctx.prior_anchor[j] - (x[j] - ctx.anchor[j])
        rate += v[j] * remainder
        derivative && (slope -= (x[j] - flow.μ[j]) * remainder)
    end
    return rate, slope
end
function _prior_endpoint(path, state, flow, t)
    if path.g.finite isa Val{true}
        y = first(_prior_rate(path, state, flow, t, false))
        δ = cbrt(eps(Float64))
        l = first(_prior_rate(path, state, flow, t - δ, false))
        r = first(_prior_rate(path, state, flow, t + δ, false))
        return y, (r - l) / (2δ)
    end
    return _prior_rate(path, state, flow, t, true)
end
function PDMPSamplers.deterministic_rate_cell_bound(path::PriorPath, state::PDMPSamplers.AbstractPDMPState, flow::PDMPSamplers.AnyBoomerang, left::Real, right::Real)
    path.generation == path.g.generation[] || throw(ArgumentError("Split prior path was superseded by a new grid"))
    t, y, d = path.g.last[]
    if t != left
        y, d = _prior_endpoint(path, state, flow, left)
    end
    z, e = _prior_endpoint(path, state, flow, right)
    path.g.last[] = (right, z, e)
    remainder = PDMPSamplers._tangent_intersection_bound(Float64(left), Float64(right), y, z, d, e)
    return max(0.0, _signed_harmonic_upper(path.grid, left, right) + remainder)
end
