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


@testset "Object flow and event specifications match Julia" begin
    precision = Diagonal(ones(2))
    full = build_flow("AdaptiveBoomerang", precision, zeros(2);
        control=Dict(:object_adaptive_scheme => "fullrank", :object_refresh_rate => 0.7))
    @test !(full.Γ isa Diagonal)
    @test !(build_flow("AdaptiveBoomerang", precision, zeros(2); adaptive_scheme="fullrank").Γ isa Diagonal)
    @test PDMPSamplers.refresh_rate(full) == 0.7
    diagonal = build_flow("AdaptiveBoomerang", Matrix(precision), zeros(2);
        control=Dict(:object_adaptive_scheme => "diagonal"))
    @test diagonal.Γ isa Diagonal
    fixed = build_flow("Boomerang", precision, zeros(2);
        control=Dict(:object_refresh_rate => 0.5))
    @test PDMPSamplers.refresh_rate(fixed) == 0.5
    @test_throws DimensionMismatch build_flow("ZigZag", precision, zeros(2);
        control=Dict(:object_flow_dimension => 3))

    alg = GridThinningStrategy()
    direct = wrap_sticky(alg, true, nothing, nothing, [true, false];
        release_rates=[0.4, Inf])
    @test direct.κ == [0.4, Inf]
    @test direct.can_stick == BitVector([true, false])
    @test direct.alg === alg
    @test_throws DimensionMismatch PDMPSamplersRBridge._as_flow_mean(1.0, 2)
    @test_throws DimensionMismatch PDMPSamplersRBridge._as_flow_cov(1.0, 2)
    @test_throws DimensionMismatch PDMPSamplersRBridge._to_precision(ones(1,1), 2)
    @test PDMPSamplersRBridge._as_flow_mean(1.0, 1) == [1.0]
    @test PDMPSamplersRBridge._as_flow_cov(2.0, 1) == reshape([2.0], 1, 1)
    slab = Dict(:type => "dense_gaussian", :mean => [0.0, 0.0], :cov => [1.0 0.3; 0.3 1.0], :coef => [1, 2])
    @test PDMPSamplersRBridge._coef_indices(slab, String[], [true, false], 2) == [1, 2]
    @test_throws ArgumentError PDMPSamplersRBridge._coef_indices(slab, String[], [true,false,true], 3)
    aggregate = wrap_dependent_sticky(alg, true, Dict(:prob => [0.5, 1.0]), slab,
        [true, false], ZigZag(2))
    @test aggregate.can_stick == BitVector([true, false])
    @test_throws ArgumentError wrap_dependent_sticky(alg, true, Dict(:prob => [0.5, 1.0]), slab,
        [true, true], ZigZag(2))
end
