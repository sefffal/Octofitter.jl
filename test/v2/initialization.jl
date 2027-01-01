# `initialize!`: pathfinder has to actually run. When it throws, `initialize!`
# carries on with every starting point set to the global optimizer's result, so a
# broken pathfinder shows up only as a warning. These tests turn it into a failure.

using Test
using Octofitter
using Octofitter: AutoFiniteDiff, AutoForwardDiff
using Distributions
using Logging
using Random

function init_test_system(; filter=identity)
    A = Octofitter.Body(name="A", variables=@variables begin
        mass_sampled ~ truncated(Normal(1.2, 0.1), lower=0.1)
        mass = $filter(mass_sampled)
    end)
    b = Octofitter.Body(name="b", about=A, variables=@variables begin
        mass = 0.0
        a ~ Uniform(0, 100)
        e ~ Uniform(0.0, 0.5)
        i ~ Sine()
        ω ~ UniformCircular()
        Ω ~ UniformCircular()
        θ ~ UniformCircular()
        epoch = 50420.0
    end)
    astrom = RelAstromObs((
            epoch=[50000, 50120, 50240, 50360, 50480, 50600, 50720, 50840],
            ra=[-505.764, -502.57, -498.209, -492.678, -485.977, -478.11, -469.08, -458.896],
            dec=[-66.9298, -37.4722, -7.92755, 21.6356, 51.1472, 80.5359, 109.729, 138.651],
            σ_ra=fill(10.0, 8), σ_dec=fill(10.0, 8));
        target=b, ref=A, name="relastrom")
    return Octofitter.System(name="inittest", bodies=[A, b], observations=[astrom],
        variables=@variables begin plx ~ truncated(Normal(50.0, 0.02), lower=0.1) end)
end

# Run `initialize!` and return the warnings it logged.
function init_warnings(rng, model; kw...)
    logs, _ = Test.collect_test_logs(; min_level=Logging.Warn) do
        initialize!(rng, model; nruns=4, ndraws=200, verbosity=1, kw...)
    end
    return logs
end
is_fallback(record) = startswith(string(record.message), "Pathfinder")

# A generator that, like Pigeons' `SplittableRandom`, supports `rand` but not `copy`.
struct UncopyableRNG <: Random.AbstractRNG
    parent::Random.Xoshiro
end
Base.rand(r::UncopyableRNG, s::Random.SamplerType{T}) where {T<:Union{Bool,Base.BitInteger}} = rand(r.parent, s)
Random.rng_native_52(::UncopyableRNG) = UInt64
Base.copy(::UncopyableRNG) = error("this generator cannot be copied")

@testset "pathfinder runs on an ordinary model" begin
    model = Octofitter.LogDensityModel(init_test_system(); verbosity=0)
    @testset "$(nameof(typeof(rng)))" for rng in (Random.Xoshiro(1), UncopyableRNG(Random.Xoshiro(1)))
        model.starting_points = nothing
        logs = init_warnings(rng, model)
        @test !any(is_fallback, logs)
        # A fallback sets all of these to one point.
        @test length(unique(model.starting_points)) > 10
    end
end

# A likelihood ForwardDiff cannot differentiate, e.g. one calling a package whose
# types only hold `Float64`.
float_only(x::Float64) = x

@testset "pathfinder follows the model's autodiff backend" begin
    model = Octofitter.LogDensityModel(init_test_system(filter=float_only);
        autodiff=AutoFiniteDiff(), verbosity=0)
    logs = init_warnings(Random.Xoshiro(1), model)
    @test !any(is_fallback, logs)
    @test length(unique(model.starting_points)) > 10

    # Asking for ForwardDiff explicitly must still be honoured. It cannot work on
    # this model, which is also how to check what a failure reports.
    model.starting_points = nothing
    logs = init_warnings(Random.Xoshiro(1), model; pathfinder_autodiff=AutoForwardDiff())
    record = only(Iterators.filter(is_fallback, logs))
    err, backtrace = record.kwargs[:exception]
    @test err isa MethodError
    @test err.f === float_only
    @test !isempty(backtrace)
    @test length(unique(model.starting_points)) == 1
end
