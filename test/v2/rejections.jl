# Which failures during a log-density evaluation reject the proposal, which stop
# the run, and what the user is told either way (#182).

using Octofitter
using Octofitter: rejection_summary
using Distributions, Logging, PlanetOrbits, Random, Test

# A one-companion model whose `a` (or whatever `b_vars` derives) is the variable
# under test. Parameters, in order: k, A_mass, b_e.
function rj_system(b_vars; name="rj", sysvars=(@variables begin
        k ~ Uniform(1, 2)
        plx = 30.0
    end), obsvars=(@variables begin end))
    A = Octofitter.Body(name="A", variables=@variables begin mass ~ Uniform(0.5, 1.5) end)
    b = Octofitter.Body(name="b", about=A, variables=b_vars)
    obs = RelAstromObs((epoch=[57000.0, 57500.0], ra=[100.0, 110.0], dec=[50.0, 40.0],
            σ_ra=[20.0, 20.0], σ_dec=[20.0, 20.0]); target=b, ref=A, name="astrom",
        variables=obsvars)
    return Octofitter.System(; name, bodies=[A, b], observations=[obs], verbosity=0,
        variables=sysvars)
end

# e > 0.45 is a tenth of the prior: the "bug on one branch" of #182.
rj_sqrt() = rj_system(@variables begin
    mass = 0.0
    e ~ Uniform(0, 0.5)
    a = e > 0.45 ? sqrt(-e) : 3.0 + e
end)
rj_undef() = rj_system(@variables begin
    mass = 0.0
    e ~ Uniform(0, 0.5)
    a = e > 0.45 ? 3.0 + not_a_variable : 3.0 + e
end)
rj_method() = rj_system(@variables begin
    mass = 0.0
    e ~ Uniform(0, 0.5)
    a = e > 0.45 ? 3.0 + sqrt("e") : 3.0 + e
end)
const RJ_GOOD = [1.5, 1.0, 0.2]
const RJ_BAD = [1.5, 1.0, 0.47]

# Gradients dominate the compile time and most testsets here do not need one.
rj_model(sys; kwargs...) = Octofitter.LogDensityModel(sys; autodiff=false, kwargs...)

function rj_logged(f; level=Logging.Info)
    logger = Test.TestLogger(min_level=level)
    val = Logging.with_logger(f, logger)
    return val, logger.logs
end
rj_warnings(logs) = [string(r.message) for r in logs if r.level == Logging.Warn]

@testset "a DomainError in a derived variable rejects the proposal (#182)" begin
    # The reported case: `AnchoredFrame`'s barycentre direction has no solution
    # for a body thrown far enough away.
    A = Octofitter.Body(name="A", variables=@variables begin
        mass ~ truncated(Normal(1.0, 0.05), lower=0.1)
    end)
    b = Octofitter.Body(name="b", about=A, variables=@variables begin
        mass = 0.5
        x ~ Normal(0, 3e6); y ~ Normal(0, 3e6); z ~ Normal(0, 3e6)
        vx ~ Normal(0, 1); vy ~ Normal(0, 1); vz ~ Normal(0, 1)
        epoch = 57388.0
    end)
    obs = RelAstromObs((epoch=[57000.0, 57500.0], ra=[100.0, 110.0], dec=[50.0, 40.0],
            σ_ra=[2.0, 2.0], σ_dec=[2.0, 2.0]); target=b, ref=A, name="astrom")
    sys = Octofitter.System(name="anch", bodies=[A, b], observations=[obs], verbosity=0,
        variables=AnchoredFrame(A; ref_epoch=57388.0, variables=@variables begin
            ra_A = 24.2; dec_A = -60.0; plx_A ~ Normal(74.0, 0.1)
            pmra_A ~ Normal(-172, 1); pmdec_A ~ Normal(-381, 1); rv_A ~ Normal(-26900, 10)
        end))
    model = Octofitter.LogDensityModel(sys; verbosity=0)

    rng = Random.Xoshiro(1)
    draws = [collect(model.sample_priors(rng)) for _ in 1:300]
    bad = filter(draws) do θ
        try
            model.arr2nt(θ)
            false
        catch err
            err isa DomainError || rethrow()
            true
        end
    end
    @test 0 < length(bad) < 300      # the prior straddles the edge
    Octofitter._reset_rejections!()
    for θ in bad
        @test model.ℓπcallback(model.link(θ)) === -Inf
    end
    val, grad = model.∇ℓπcallback(model.link(first(bad)))
    @test val === -Inf
    @test all(isfinite, grad)

    s = Octofitter._summarize()
    @test s.rejected == s.evaluations ≥ length(bad) + 1
    @test all(k -> k.site === :variables, s.kinds)
    @test occursin("barycentre_direction", first(s.kinds).traceback)
    @test startswith(first(s.kinds).location, "variable `")
end

@testset "a bug on a rarely taken branch surfaces, naming the variable" begin
    for (mk, T) in ((rj_undef, UndefVarError), (rj_method, MethodError))
        # At construction: a warning carrying the error itself, even when quiet.
        # (Or an outright error, if the draw it starts from is on that branch.)
        model = logs = nothing
        for seed in 1:20
            Random.seed!(seed)
            try
                model, logs = rj_logged(() -> Octofitter.LogDensityModel(mk(); verbosity=0))
                break
            catch err
                err isa T || rethrow()
            end
        end
        found = [r for r in logs if r.level == Logging.Warn && haskey(r.kwargs, :exception)]
        @test length(found) == 1
        @test first(only(found).kwargs[:exception]) isa T

        # During sampling: thrown, not scored, on the value and gradient paths.
        @test isfinite(model.ℓπcallback(model.link(RJ_GOOD)))
        for f in (model.ℓπcallback, model.∇ℓπcallback)
            err, st = try
                f(model.link(RJ_BAD)), nothing
            catch err
                err, stacktrace(catch_backtrace())
            end
            @test err isa T
            @test any(fr -> endswith(string(fr.file), "@variables b.a"), st)
        end
    end
end

@testset "a domain failure that is really a bug is reported" begin
    # `sqrt(-e)` cannot be told from a real limit by its type, so it is rejected,
    # and the model says so before anyone samples it.
    model, logs = rj_logged(() -> rj_model(rj_sqrt(); verbosity=1))
    msg = only(rj_warnings(logs))
    @test occursin("variable `b.a`", msg)
    @test occursin("fell outside the model's domain", msg)
    n = parse(Int, match(r"(\d+) of 1000 draws", msg)[1])
    @test 60 < n < 140                       # e > 0.45 is 10% of the prior
    @test occursin("Stacktrace", msg)
    @test model.ℓπcallback(model.link(RJ_BAD)) === -Inf
    @test isfinite(model.ℓπcallback(model.link(RJ_GOOD)))

    # Can be skipped, and says nothing about a model with nothing wrong.
    _, logs = rj_logged(() -> rj_model(rj_sqrt(); verbosity=1, prior_checks=0))
    @test isempty(rj_warnings(logs))
    fine = rj_system(@variables begin mass = 0.0; e ~ Uniform(0, 0.5); a = 3.0 + e end)
    _, logs = rj_logged(() -> rj_model(fine; verbosity=1))
    @test isempty(rj_warnings(logs))
end

@testset "division by zero, which throws nothing in Julia" begin
    # As an orbital element: Inf, which PlanetOrbits rejects.
    sys = rj_system(@variables begin mass = 0.0; e ~ Uniform(0, 0.5); a = system.k / 0 end)
    model, logs = rj_logged(() -> rj_model(sys; verbosity=1))
    msg = only(rj_warnings(logs))
    @test occursin("every one of 1000", msg)
    @test occursin("b.a (1000)", msg)

    # Somewhere no constructor validates it: the log-likelihood is NaN.
    sys = rj_system((@variables begin mass = 0.0; e ~ Uniform(0, 0.5); a = 3.0 + e end);
        obsvars=(@variables begin jitter = 0.0 * (system.k / 0) end))
    model, logs = rj_logged(() -> rj_model(sys; verbosity=1))
    msg = only(rj_warnings(logs))
    @test occursin("NaN log-likelihood", msg)
    @test occursin("astrom.jitter", msg)
end

@testset "the check leaves the global random stream alone" begin
    sys = rj_sqrt()
    after(n) = (Random.seed!(5); rj_model(sys; verbosity=0, prior_checks=n); rand())
    @test after(0) == after(1000)
end

@testset "failures while building orbits and evaluating likelihoods" begin
    sys = rj_sqrt()
    nt = Octofitter.make_arr2nt(sys)(RJ_GOOD)
    G = Octofitter.GeneratedLnLike
    @test_throws MethodError G(_ -> sqrt("x"), (_...) -> 0.0)(sys, nt)
    @test_throws MethodError G(_ -> nothing, (_...) -> sqrt("x"))(sys, nt)
    @test G(_ -> sqrt(-1.0), (_...) -> 0.0)(sys, nt) === -Inf
    @test G(_ -> nothing, (_...) -> sqrt(-1.0))(sys, nt) === -Inf
    # A parallax of exactly zero is an `ErrorException` in PlanetOrbits.
    noplx = G(_ -> error("starting parallax is zero"), (_...) -> 0.0)
    @test noplx(sys, merge(nt, (; plx=0.0))) === -Inf
    @test_throws ErrorException noplx(sys, nt)
end

# A likelihood that fails *inside* the scratch arena.
struct RJDomainObs <: Octofitter.AbstractObs
    table::Octofitter.Table
end
RJDomainObs() = RJDomainObs(Octofitter.Table(epoch=collect(50000.0:1.0:50400.0)))
Octofitter.likelihoodname(::RJDomainObs) = "rjdom"
Octofitter.ln_like(::RJDomainObs, ctx::Octofitter.ObsContext) =
    log(ctx.θ_system.bodies.b.e - 0.1)

@testset "a rejection inside a likelihood gives its scratch memory back" begin
    A = Octofitter.Body(name="A", variables=@variables begin mass = 1.0 end)
    b = Octofitter.Body(name="b", about=A, variables=@variables begin
        mass = 0.0; e ~ Uniform(0, 0.5); a = 3.0
    end)
    sys = Octofitter.System(name="arena", bodies=[A, b], observations=[RJDomainObs()],
        verbosity=0, variables=@variables begin plx = 30.0 end)
    model = rj_model(sys; verbosity=0)
    good, bad = model.link([0.3]), model.link([0.05])
    ref = model.ℓπcallback(good)
    @test isfinite(ref)
    buf = Octofitter.Bumper.default_buffer()
    before = (buf.current, length(buf.slabs))
    for _ in 1:200
        model.ℓπcallback(bad) === -Inf || error("not rejected")
    end
    @test (buf.current, length(buf.slabs)) == before
    @test model.ℓπcallback(good) === ref
end

@testset "the tally: threads, worker files, merging" begin
    model = rj_model(rj_sqrt(); verbosity=0)
    good, bad = model.link(RJ_GOOD), model.link(RJ_BAD)
    Octofitter._reset_rejections!()
    @sync for _ in 1:8
        Threads.@spawn for i in 1:500
            model.ℓπcallback(isodd(i) ? bad : good)
        end
    end
    s = Octofitter._summarize()
    @test s.evaluations == 4000
    @test s.rejected == 2000
    @test only(s.kinds).count == 2000
    @test only(s.kinds).location == "variable `b.a`"

    # What a worker process leaves behind reads back the same, and adds up.
    mktempdir() do dir
        Octofitter._write_rejections(dir)
        @test Octofitter._read_rejections(dir) == s
        @test Octofitter._read_rejections(mktempdir()).rejected == 0
    end
    both = Octofitter._merge_summaries([s, s])
    @test both.rejected == 4000 && only(both.kinds).count == 4000

    # Half the evaluations: a warning with the traceback. Few: one line. None: nothing.
    _, logs = rj_logged(() -> Octofitter._report_rejections(s))
    @test occursin("Stacktrace", only(rj_warnings(logs)))
    _, logs = rj_logged(() -> Octofitter._report_rejections(merge(s, (; evaluations=10^6))))
    @test isempty(rj_warnings(logs)) && length(logs) == 1
    @test rejection_summary().evaluations == 10^6
    _, logs = rj_logged(() -> Octofitter._report_rejections(merge(s, (; rejected=0))))
    @test isempty(logs)
end

@testset "examples of a resolved parameter set come from inside the domain" begin
    # 99% of this prior is outside the domain.
    narrow = rj_system((@variables begin mass = 0.0; e ~ Uniform(0, 0.5); a = 3.0 + system.s end);
        sysvars=(@variables begin
            k ~ Uniform(0, 1)
            s = sqrt(k - 0.99)
            plx = 30.0
        end))
    for seed in 1:3
        Random.seed!(seed)
        model = rj_model(narrow; verbosity=0)
        chain = Octofitter.result2mcmcchain([model.arr2nt([0.995, 1.0, 0.2])])
        @test Octofitter.mcmcchain2result(model, chain, 1).k ≈ 0.995
    end
    # Nothing to draw: the error itself, at construction.
    never = rj_system((@variables begin mass = 0.0; e ~ Uniform(0, 0.5); a = sqrt(-1.0 - e) end))
    @test_throws DomainError Logging.with_logger(Logging.NullLogger()) do
        rj_model(never; verbosity=0)
    end
end

@testset "samplers survive the edge and report it" begin
    model = rj_model(rj_sqrt(); verbosity=0)
    chain, logs = rj_logged() do
        octofit_rejection(Random.Xoshiro(1), model; draws=5000, verbosity=1)
    end
    @test all(<=(0.45), chain[:b_e])
    s = rejection_summary()
    @test 0.05 < s.rejected / 5000 < 0.15
    @test any(r -> occursin("variable `b.a`", string(r.message)), logs)
end

@testset "the report names the variable on Windows too" begin
    frame(func, file, line) = Base.StackTraces.StackFrame(func, Symbol(file), line)
    for (sep, root) in (("/", "/home/me/"), ("\\", "C:\\me\\"))
        inbase = frame(:sqrt, ".$(sep)math.jl", 645)
        variable = frame(Symbol("macro expansion"), ".$(sep)@variables b.a", 1)
        mine = frame(:myfunc, "$(root)model.jl", 12)
        @test Octofitter._throw_location(:variables, [inbase, variable]) == "variable `b.a`"
        @test Octofitter._throw_location(:likelihood, [inbase, mine]) == "myfunc at model.jl:12"
        @test Octofitter._throw_location(:likelihood, [inbase]) == "unknown location"
    end
end
