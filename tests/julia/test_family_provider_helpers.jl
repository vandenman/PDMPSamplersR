using Test, PDMPSamplers, BridgeStan
include(joinpath(@__DIR__, "..", "..", "inst", "julia", "main_interface_function.jl"))
const RB = PDMPSamplersRBridge

@testset "reference-category softmax preserves input and supports aliasing" begin
    for logits in ([0.0], [30.0, -30.0], [-30.0, -29.0],
            [0.2, -1.3, 0.7], [1000.0, 999.0], [-1000.0, -999.0])
        original = copy(logits)
        out = similar(logits)
        @test RB._reference_category_softmax!(out, logits) === out
        @test logits == original
        high_precision = exp.(BigFloat.(logits))
        expected = Float64.(high_precision ./ (1 + sum(high_precision)))
        @test out ≈ expected rtol=2e-15 atol=0.0
        aliased = copy(logits)
        @test RB._reference_category_softmax!(aliased, aliased) === aliased
        @test isequal(out, aliased)
        @test all(isfinite, out)
    end
    # A zero reference logit is part of the denominator, even though omitted
    # from the output: three equally likely categories leave two probabilities.
    @test RB._reference_category_softmax!(zeros(2), zeros(2)) == fill(1/3, 2)
    matrix = [30.0 -30.0; 0.2 0.7]
    expected = RB._reference_category_softmax!(zeros(2), copy(matrix[1, :]))
    RB._reference_category_softmax!(@view(matrix[1, :]), @view(matrix[1, :]))
    @test matrix[1, :] == expected
    @test matrix[2, :] == [0.2, 0.7]
end

@testset "sparse row residuals preserve offsets and noncontiguous coordinates" begin
    X = zeros(5,12)
    X[1,2], X[1,12], X[3,7], X[5,1] = -1., 1., 2., -0.5
    idx = collect(2:2:24)
    x = collect(1.:24.)
    @test isnothing(RB._sparse_rows(ones(5,12)))
    @test isnothing(RB._sparse_rows(zeros(5,2)))
    @test !isnothing(RB._sparse_rows(X))
    for rows in (nothing, RB._sparse_rows(X)), i in axes(X,1)
        ctx = (;predictor_designs=[X], predictor_indices=[idx],
            offsets=fill(0.75,5,1), sparse_rows=[rows])
        @test RB._subsampling_eta(ctx,i,1,x) == 0.75 + sum(X[i,:].*x[idx])
        out = ones(24)
        expected = copy(out)
        expected[idx] .+= X[i,:] .* 1.5
        RB._add_subsampling_predictor!(out,ctx,i,1,1.5)
        @test out == expected
    end
end

using SparseArrays, Random, LinearAlgebra

function mark_allocations(env,state,flow,subset)
    @allocated begin
        mass,_ = PDMPSamplers.grid_residual_screen(env,state,flow,0.2)
        PDMPSamplers.grid_mark_bound(env,state,flow,0.2,subset,1.,0.,mass)
    end
end

@testset "sparse affine logit certificates across a closed cell" begin
    rng = Xoshiro(747)
    d,n = 17,51
    idx = randperm(rng,d)[1:13]
    X = sprandn(rng,n,length(idx),.16)
    X[:,1] = randn(rng,n)
    anchor = randn(rng,d)
    offsets = randn(rng,n,1)
    weights = 5rand(rng,n)
    pred = X*anchor[idx] .+ offsets
    prob = RB.LogExpFunctions.logistic.(pred)
    subset = randperm(rng,n)[1:10]
    for hcv in (true,false), flow in (ZigZag(d),BouncyParticle(d,0.),Boomerang(d,.3))
        ctx = (; sparse_rows=[sparse(transpose(X))],predictor_indices=[idx],d,N=n,
            use_hcv=hcv,hcv_damping=12.,offsets,observation_multipliers=weights)
        env = RB._design_envelope(ctx,anchor,pred,prob)
        x,v = randn(rng,d),randn(rng,d)
        state = PDMPSamplers.PDMPState(0.,SkeletonPoint(x,v))
        @test !last(PDMPSamplers.grid_residual_screen(env,state,flow,0.))
        cell = similar(env.scales)
        PDMPSamplers.component_cell_scales!(cell,env,state,flow,0.,4.)
        for t in range(0.,4.,length=41)
            z,w = flow isa Boomerang ? (x*cos(t)+v*sin(t),v*cos(t)-x*sin(t)) : (x+t*v,v)
            eta = X*z[idx] .+ offsets
            a = hcv ? 12/(12+sum(abs2,z-anchor)) : 0.
            r = @. weights*(RB.LogExpFunctions.logistic(eta)-prob-a*prob*(1-prob)*(eta-pred))
            rowrate = abs.(X)*abs.(w[idx]) .* abs.(vec(r))
            point = PDMPSamplers.component_scales!(similar(cell),env,state,flow,t)
            @test all(point .<= cell .+ 1e-12)
            mass,early = PDMPSamplers.grid_residual_screen(env,state,flow,t)
            @test early && mass ≈ dot(cell,env.totals)
            @test sum(rowrate) <= dot(point,env.totals)+1e-12
            bound = PDMPSamplers.grid_mark_bound(env,state,flow,t,subset,2.,.4,Inf)
            @test .4+2sum(rowrate[subset]) <= bound+1e-12
        end
        mark_allocations(env,state,flow,subset)
        @test mark_allocations(env,state,flow,subset) == 0
        @test !last(PDMPSamplers.grid_residual_screen(env,state,flow,5.))
    end
end

@testset "logit remainder across anchor and damping intervals" begin
    rng = Xoshiro(8362)
    for i in 1:2000
        a = i%2==0 ? 5rand(rng) : 50rand(rng)
        b = a + rand(rng)
        L = 10. ^ (6rand(rng)-4)
        lo,hi = extrema(rand(rng,2))
        bound = RB._logit_bin_bound(a,b,L,lo,hi)
        for anchor in (a,b,a+(b-a)*rand(rng)), α in (lo,hi), t in (-L,L,L*(2rand(rng)-1))
            p = RB.LogExpFunctions.logistic(anchor)
            r = RB.LogExpFunctions.logistic(anchor+t)-p-α*p*(1-p)*t
            @test abs(r) <= bound + 1e-12
        end
    end
end

@testset "repeated row norms and signed batch thinning" begin
    rng = Xoshiro(184)
    d,n = 9,48
    idx = [9,1,3,2,6,5]
    X = zeros(n,6)
    for i in 1:n
        X[i,1] = isodd(i) ? -1.5 : 1.5
        X[i,2+i%5] = .25
    end
    anchor = randn(rng,d)
    pred = reshape(4rand(rng,n).-2,n,1)
    offsets = pred .- X*anchor[idx]
    weights = 10rand(rng,n)
    prob = RB.LogExpFunctions.logistic.(pred)
    subset = randperm(rng,n)[1:12]
    for hcv in (true,false), flow in (ZigZag(d),BouncyParticle(d,0.),Boomerang(Diagonal(ones(d)),randn(rng,d),.3))
        ctx = (; sparse_rows=[sparse(transpose(X))],predictor_indices=[idx],d,N=n,
            use_hcv=hcv,hcv_damping=10.,offsets,observation_multipliers=weights)
        env = RB._design_envelope(ctx,anchor,pred,prob)
        @test !isnothing(env.component_scales!.bins)
        old = RB._design_envelope(ctx,anchor,pred,prob;tighten=false)
        for width in (.001,.3,4.)
            x,v = randn(rng,d),randn(rng,d)
            state = PDMPSamplers.PDMPState(0.,SkeletonPoint(x,v))
            PDMPSamplers.component_cell_scales!(env.cell_scales,env,state,flow,0.,width)
            PDMPSamplers.component_cell_scales!(old.cell_scales,old,state,flow,0.,width)
            for t in range(0.,width,length=21)
                z,w = flow isa Boomerang ? (flow.μ+(x-flow.μ)*cos(t)+v*sin(t),
                    v*cos(t)-(x-flow.μ)*sin(t)) : (x+t*v,v)
                eta = X*z[idx] .+ offsets
                α = hcv ? 10/(10+sum(abs2,z-anchor)) : 0.
                r = vec(@. weights*(RB.LogExpFunctions.logistic(eta)-prob-α*prob*(1-prob)*(eta-pred)))
                rowrate = abs.(X)*abs.(w[idx]) .* abs.(r)
                mass,early = PDMPSamplers.grid_residual_screen(env,state,flow,t)
                previous,_ = PDMPSamplers.grid_residual_screen(old,state,flow,t)
                @test early && mass <= previous + 1e-10
                bounds = [PDMPSamplers.observation_residual_bound(env,i) for i in 1:n]
                @test all(rowrate .<= bounds .+ 1e-10)
                @test sum(bounds) ≈ mass
                roof = .4+2sum(bounds[subset])
                actual = flow isa ZigZag ? sum(rowrate[subset]) : max(0.,dot(X[subset,:]*w[idx],r[subset]))
                mark = PDMPSamplers.grid_mark_bound(env,state,flow,t,subset,2.,.4,roof)
                @test .4+2actual <= mark+1e-10 <= roof+1e-10
            end
            mark_allocations(env,state,flow,subset)
            @test mark_allocations(env,state,flow,subset)==0
        end
    end
end

@testset "logit table budget widens bins then falls back" begin
    rows = sparse(ones(1,20))
    for (width,expected) in ((.5,10),(1.,0))
        pred = reshape(width .* (0:19),20,1)
        bins = RB._logit_bins((N=20,),rows,[1],[1],1,pred)
        @test (isnothing(bins) ? 0 : length(bins.lower)) == expected
    end
end

@testset "column certificates, sparse draws and damping" begin
    rng=Xoshiro(571)
    n,d=80,21
    idx=sort(randperm(rng,d)[1:15])
    X=sprandn(rng,n,length(idx),.16)
    anchor=randn(rng,d)
    offsets=randn(rng,n,1)
    pred=X*anchor[idx] .+ offsets
    prob=RB.LogExpFunctions.logistic.(pred)
    weights=rand(rng,n)
    weights[1:10].=0
    subset=randperm(rng,n)[1:12]
    for hcv in (true,false), flow in (ZigZag(d),BouncyParticle(d,0.),Boomerang(Diagonal(ones(d)),randn(rng,d),.3))
        ctx=(;sparse_rows=[sparse(transpose(X))],predictor_indices=[idx],d,N=n,
            use_hcv=hcv,hcv_damping=10.,offsets,observation_multipliers=weights)
        e=RB._column_envelope(ctx,anchor,pred,prob)
        @test PDMPSamplers.validate_subsampling_grid_envelope(flow,e) === nothing
        @test PDMPSamplers.n_observations(e)==n
        @test nnz(e.weights) <= 2nnz(X)
        for width in (.02,.5,7.)
            x,v=randn(rng,d),randn(rng,d)
            state=PDMPSamplers.PDMPState(0.,SkeletonPoint(x,v))
            PDMPSamplers.component_cell_scales!(e.cell_scales,e,state,flow,0.,width)
            for t in range(0.,width,length=41)
                z,w = flow isa Boomerang ? (flow.μ+(x-flow.μ)*cos(t)+v*sin(t),
                    v*cos(t)-(x-flow.μ)*sin(t)) : (x+t*v,v)
                eta=X*z[idx] .+ offsets
                α=hcv ? 10/(10+sum(abs2,z-anchor)) : 0.
                r=vec(@. weights*(RB.LogExpFunctions.logistic(eta)-prob-α*prob*(1-prob)*(eta-pred)))
                rowrate=abs.(X)*abs.(w[idx]) .* abs.(r)
                mass,early=PDMPSamplers.grid_residual_screen(e,state,flow,t)
                bounds=[PDMPSamplers.observation_residual_bound(e,i) for i in 1:n]
                @test early && mass ≈ sum(bounds)
                @test all(rowrate .<= bounds .+ 1e-10)
                roof=.4+2sum(bounds[subset])
                actual=flow isa ZigZag ? sum(rowrate[subset]) : max(0.,dot(X[subset,:]*w[idx],r[subset]))
                mark=PDMPSamplers.grid_mark_bound(e,state,flow,t,subset,2.,.4,roof)
                @test .4+2actual <= mark+1e-10 <= roof+1e-10
            end
            if width>.2
                mark_allocations(e,state,flow,subset)
                @test mark_allocations(e,state,flow,subset)==0
            end
            point=PDMPSamplers.total_residual_bound(e,state,flow,.1)
            @test !last(PDMPSamplers.grid_residual_screen(e,state,flow,.1))
            @test first(PDMPSamplers.grid_residual_screen(e,state,flow,.1)) ≈ point
        end
        freq=zeros(n)
        for i in 1:50000
            j=PDMPSamplers.draw_component(rng,e,last(e.cumulative_masses))
            freq[PDMPSamplers.draw_distinguished(rng,e,j)]+=1
        end
        p=e.weights'*e.scales/last(e.cumulative_masses)
        @test all(abs.(freq/50000-p) .<= 6sqrt.(p.*(1 .-p)/50000) .+ .0002)
    end
end

@testset "Split Student-t prior on a moving Boomerang path" begin
    P = PDMPSamplers
    # t(3) and standard Gaussian, anchored at zero, plus a linear potential.
    grad!(out, x) = (out[1] = 4x[1] / (3 + x[1]^2); out[2] = x[2]; out)
    hvp(x, v) = [4(3 - x[1]^2) * v[1] / (3 + x[1]^2)^2, v[2]]
    prior = (; grad = P.FullGradient(grad!), hvp)
    flow = Boomerang(2, 0.3)
    for finite in (false, true)
        ctx = (; d = 2, anchor = zeros(2), prior_anchor = zeros(2),
            full_anchor = [0.8, -0.5], prior_x = zeros(2), use_hcv = false,
            hcv_damping = 0.0, calls = RB.SubsamplingBridgeCallCounts())
        g = RB.SplitPrior(grad!, ctx, prior, finite)
        state = P.PDMPState(0.0, SkeletonPoint([0.6, 0.4], [1.2, -0.7]))
        path = P.prepare_subsampling_grid(nothing, g, state, flow)
        for width in (0.025, 0.1, 0.4), left in (0.0, width)
            right = left + width
            bound = P.deterministic_rate_cell_bound(path, state, flow, left, right)
            for t in range(left, right; length = 51)
                point = deepcopy(state)
                P.move_forward_time!(point, t, flow)
                x, v = point.ξ.x, point.ξ.θ
                rate = sum(v .* (grad!(zeros(2), x) + ctx.full_anchor - x))
                @test max(0.0, rate) <= bound + 1e-10
            end
        end
        P.prepare_subsampling_grid(nothing, g, state, flow)
        @test_throws ArgumentError P.deterministic_rate_cell_bound(path, state, flow, 0.0, 0.1)
    end
end
