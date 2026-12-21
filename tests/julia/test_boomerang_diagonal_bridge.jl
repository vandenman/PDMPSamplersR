using Test
using LinearAlgebra
using PDMPSamplers

include(normpath(joinpath(@__DIR__, "..", "..", "inst", "julia",
    "main_interface_function.jl")))
using .PDMPSamplersRBridge

@testset "Boomerang bridge preserves diagonal covariance structure" begin
    covariance = Matrix(Diagonal([0.25, 1.5, 8.0, 0.04]))
    precision = PDMPSamplersRBridge._to_precision(covariance, 4)
    @test precision isa Diagonal
    @test precision.diag == 1.0 ./ diag(covariance)

    flow = PDMPSamplersRBridge.build_flow("Boomerang", precision, zeros(4))
    @test flow isa PDMPSamplers.Boomerang
    @test flow.Γ isa Diagonal
    @test flow.L isa Diagonal
    @test flow.ΣL isa Diagonal
    @test abs2.(flow.ΣL.diag) ≈ diag(covariance)

    bps = PDMPSamplersRBridge.build_flow(
        "PreconditionedBPS", precision, zeros(4); refresh_rate=0.7)
    zigzag = PDMPSamplersRBridge.build_flow(
        "PreconditionedZigZag", precision, zeros(4))
    @test bps.metric isa PDMPSamplers.DiagonalPreconditioner
    @test zigzag.metric isa PDMPSamplers.DiagonalPreconditioner
    @test bps.metric.scale ≈ sqrt.(diag(covariance))
    @test zigzag.metric.scale ≈ sqrt.(diag(covariance))
    @test !(bps.metric.scale == ones(4))

    dense_covariance = [1.0 0.2; 0.2 2.0]
    dense_precision = PDMPSamplersRBridge._to_precision(dense_covariance, 2)
    @test !(dense_precision isa Diagonal)
    @test Matrix(dense_precision) ≈ inv(dense_covariance)
end

@testset "inspect fitted Boomerang structures and adaptation" begin
    Q = [3. 0 1; 0 2 1; 1 1 4]
    grad(x) = (-dot(x,Q,x)/2,-Q*x)
    for structure in (:dense,:block,:sparse)
        ref = laplace_reference(zeros(3);logdensity_gradient=grad,
            logdensity_hessian=x->(grad(x)...,-Q),structure,strict=true)
        for adapt in (:fixed,:mean,:lowrank)
            flow = AdaptiveBoomerang(ref;adapt)
            start(i) = PDMPSamplersRBridge._fitted_start(PDMPSamplers._make_chain_rng(42,i),ref,flow)
            @test start(1).x == start(1).x != start(2).x
            @test start(1).x != ref.center
            rng = PDMPSamplers._make_chain_rng(42,1)
            initial = start(1)
            @test initial.x == ref.center + PDMPSamplers.initialize_velocity(rng,flow,3)
            @test initial.θ == PDMPSamplers.initialize_velocity(rng,flow,3)
            @test PDMPSamplersRBridge._resolved_flow_covariance(flow) ≈ inv(Q)
            trace = PDMPSamplers.PDMPTrace([0.,1.], zeros(3,2), zeros(3,2), flow)
            chains = PDMPChains([trace], [nothing], [nothing], [nothing], [nothing])
            meta = PDMPSamplersRBridge._flow_provenance(chains, "AdaptiveBoomerang",
                "diagonal", 0.3, nothing, 10.)
            @test meta.adaptive_scheme == string(adapt)
            @test meta.dynamics_adaptive == (adapt !== :fixed)
            @test meta.resolved_adaptation_interval == (adapt === :fixed ? 0. : 10.)
        end
    end
end

@testset "brms shares Julia's online storage threshold and retains draws" begin
    storage = PDMPSamplersRBridge._brms_storage
    @test isnothing(storage(9_999, 10.0, 0.1))
    @test storage(10_000, 10.0, 0.1).online_grid_spacing == 0.1
    @test storage(10_000, 10.0, 0.0).online_grid_spacing == 0.01
end
