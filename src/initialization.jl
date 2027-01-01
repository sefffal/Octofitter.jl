# This file contains functions for initializing a chain
# These functions run on a LogDensity model and store a set of 
# plausible initial positions. These shouldn't usually be the maximum
# a-posteriori estimate, but draws from an approximation of the 
# typical set.

function guess_starting_position(model::LogDensityModel, args...; kwargs...)
    return guess_starting_position(Random.default_rng(), model, args...; kwargs...)
end
# Sample IID from the prior many times and return the highest posterior density sample.
# If there is applicable planets and data, at each guess attempt a step of 
# Orbits for the Impatient (Blunt et al) to improve the rate at which samples 
# are generated close to the data.
function guess_starting_position(rng::Random.AbstractRNG, model::LogDensityModel, N=500_000, )
    if !_kepsolve_use_threads[]
        # Split the N draws into one chunk per thread, and index the per-chunk
        # buffers by chunk number. Do *not* index them by `Threads.threadid()`:
        # thread IDs are not valid buffer indices. They range up to
        # `Threads.maxthreadid()`, which exceeds `Threads.nthreads()` whenever an
        # interactive threadpool is present (`julia --threads=4` on 1.12 gives
        # nthreads 4 but runs the default pool on thread IDs 2:5), and tasks may
        # in any case migrate between threads part-way through the loop.
        nchunks = max(1, min(Threads.nthreads(), N))
        chunks = collect(Iterators.partition(1:N, cld(N, nchunks)))
        # Seed one RNG per chunk
        rngs = [
            Xoshiro(reinterpret(UInt64,rand(rng)))
            for _ in eachindex(chunks)
        ]
        bestlogposts = fill(-Inf64, length(chunks))
        bestparams = fill(model.sample_priors(rng), length(chunks))

        Threads.@threads for ichunk in eachindex(chunks)
            rng_chunk = rngs[ichunk]
            bestlogpost_chunk = bestlogposts[ichunk]
            bestparams_chunk = bestparams[ichunk]
            for _ in chunks[ichunk]
                params = model.sample_priors(rng_chunk)
                params_t = model.link(params)
                logpost = model.ℓπcallback(params_t)
                if logpost > bestlogpost_chunk
                    bestparams_chunk = params
                    bestlogpost_chunk = logpost
                end
            end
            bestlogposts[ichunk] = bestlogpost_chunk
            bestparams[ichunk] = bestparams_chunk
        end
        I_max = argmax(bestlogposts)
        return bestparams[I_max], bestlogposts[I_max]
    else
        bestparams = model.sample_priors(rng)
        bestlogpost = -Inf64
        for _ in 1:N
            params = model.sample_priors(rng)
            params_t = model.link(params)
            logpost = model.ℓπcallback(params_t)
                # println("logpost_after = ", logpost)
            if logpost > bestlogpost
                bestlogpost = logpost
                bestparams = params
            end        
        end
        return bestparams, bestlogpost
    end
end

function _get_planet_param_index(model, params, planet_key, param_name)
    # TODO: Hack! Find index in flat array corresponding to desired parameters using sentials.
    # This is really gross, we really want an nt2arr function.
    params_search_nt = model.arr2nt(params)
    if !hasproperty(params_search_nt.planets[planet_key], param_name)
        return nothing
    end
    sentinal = params_search_nt.planets[planet_key][param_name]
    return findfirst(==(sentinal), params)
end

"""
    θ_transformed = get_starting_point!!(rng=Random.default_rng(), model::LogDensityModel)

Retrieve or generate a starting point for a model. Draws samples from `model.starting_points`.
If `model.starting_points` has not yet been set, it first runs `Octofitter.initialize!(model)`.
"""
function get_starting_point!!(rng::Random.AbstractRNG, model::LogDensityModel)
    if isnothing(model.starting_points)
        initialize!(rng, model)
    end
    return rand(rng, model.starting_points)
end
function get_starting_point!!(model::LogDensityModel; kwargs...)
    return get_starting_point!!(Random.default_rng(), model; kwargs...)
end

using Optimization, OptimizationOptimJL, OptimizationBBO


_gradorder(::LogDensityProblems.LogDensityOrder{K}) where K = K

# Helper function for testing that the pathfinder initialization gives reasonable results
function _startingpoints2chain(model)
    solnts =  [(;logpost=0,model.arr2nt(model.invlink(s))...,) for s in model.starting_points]
    chn = Octofitter.result2mcmcchain(solnts,  Dict(:internals => [:logpost]))
    return chn
end





function identify_param_types(model)
    # Sample from priors to get a representative parameter vector
    sample = model.sample_priors(Random.default_rng())
    
    # Identify discrete (integer) parameters
    discrete_indices = findall(x -> x isa Integer, sample)
    continuous_indices = findall(x -> x isa AbstractFloat, sample)
    
    return discrete_indices, continuous_indices
end

"""
    initialize!(model::LogDensityModel, fixed_params=nothing; kwargs...)

Find starting points for sampling, optionally guided by values you supply as a named
tuple.

The values you give are a **starting guess**, not a constraint. They pin the parameters
they name during the global optimization stage that looks for the posterior mode, and a
guess covering *every* free variable skips that stage altogether and goes straight to the
pathfinder variational approximation, using your values as its starting point. Nothing is
held fixed after that: pathfinder varies every parameter, and sampling then proceeds
normally over all of them. To fix a variable for real, give it a value in the model itself
(`a = 3.2` rather than `a ~ …` in a `@variables` block).

See [`startingpoints!`](@ref) to set the starting points outright, with no optimization or
pathfinder at all.

The `fixed_params` guess can include:
- System-level variables: `(; plx=24.4, pmra=10.2, ...)`
- Body variables: `(; bodies=(; b=(; a=1.5, e=0.1, ...), ...))`
- Observation variables: `(; observations=(; ObsName=(; var1=val1, var2=val2, ...), ...))`

Available keyword arguments include:
 - `verbosity=1`: control extra logging, can be 0 for silent, up to 4 for debugging info
 - `pathfinder_autodiff=nothing`: what autodiff backend to use for initialization. By default, the one the model
    was built with (`LogDensityModel(sys; autodiff=...)`), or ForwardDiff if the model has no gradient of its own
    because it has discrete variables, which are held fixed here.
 - `nruns=8`: how many runs of multi-pathfinder to use
 - `ntries=2`: how many times can pathfinder fail and restart
 - `ndraws=1000`: how many draws to return from the pathfinder approximation

!!! note "Benign warning about 'Too many steps'"
    During initialization, you may see a warning like "Unrecognized stop reason: Too many
    steps (101) without any function evaluations". This warning comes from the underlying
    optimizer and is safe to ignore - it indicates the optimization has converged. See the
    FAQ for more details.

!!! note "Reproducibility of the starting points"
    Pass an explicit random number generator (`initialize!(Xoshiro(1), model)`) to pin the
    starting points. For a fixed machine and a fixed set of package versions this is
    deterministic: repeated calls return bit-identical starting points, regardless of
    `Threads.nthreads()`.

    The starting points are *not* guaranteed to match across different machines, Julia
    versions, or dependency versions. Global optimization and pathfinder both run in
    floating point, so platform differences in BLAS, CPU, and library versions propagate
    into the result. Sampling itself is reproducible once the starting points are fixed,
    so a fit reproduces exactly on the machine it was run on but may differ elsewhere.

    Note also that this function reseeds the *global* RNG (from `rng`) as part of the
    global optimization step, so it perturbs global random state as a side effect.

Example:
```julia
init_chain = initialize!(model, (;
    plx=24.4,
    pmra=10.2,
    bodies=(;
        b=(;
            a=1.5,
            e=0.1,
        )
    ),
    observations=(;
        GaiaRV=(;
            offset_gaiarv=-50.0,
            jitter_gaiarv=0.1,
        ),
        GaiaDR4=(;
            astrometric_jitter=0.05,
        )
    )
))
```
"""
function initialize!(model::LogDensityModel, fixed_params=nothing; kwargs...)
    return initialize!(Random.default_rng(), model, fixed_params; kwargs...)
end

function initialize!(rng::Random.AbstractRNG, 
    model::LogDensityModel, 
    fixed_params=nothing; 
    nruns=8, 
    ntries=2, 
    ndraws=1000, 
    verbosity=1,
    pathfinder_autodiff=nothing,
    use_pathfinder=true,
)
    # # If no fixed parameters, just call the original initializer
    # if isnothing(fixed_params)
    #     return initialize!(rng, model; nruns, ntries, ndraws, verbosity)
    # end
    
    # Extract fixed parameters and their indices
    fixed_values, fixed_indices = extract_fixed_params(model, fixed_params)
    
    if verbosity > 0 && !isempty(fixed_indices)
        @info "Initializing with $(length(fixed_indices)) fixed parameters"
    end
    
    # Create masks for fixed and variable parameters
    all_indices = collect(1:model.D)
    variable_indices = setdiff(all_indices, fixed_indices)
    
    
    # Check if we have mixed data types
    order = _gradorder(LogDensityProblems.capabilities(model))
    
    start_time = fill(time(), 1) 
    if order == 0
        # Identify discrete and continuous parameters
        sample = model.sample_priors(rng)
        discrete_indices = findall(x -> x isa Integer, sample)
        continuous_indices = findall(x -> x isa AbstractFloat, sample)
        
        # Adjust for already fixed parameters
        discrete_indices = setdiff(discrete_indices, fixed_indices)
        continuous_indices = setdiff(continuous_indices, fixed_indices)
        
        if verbosity > 0
            @info "Mixed parameter types detected" discrete=length(discrete_indices) continuous=length(continuous_indices) fixed=length(fixed_indices)
        end
        
        # 1. Sample discrete parameters and combine with fixed parameters
        verbosity > 0 && @info "Sampling for starting positions of discrete values"
        bestparams, bestlogpost = guess_starting_position_with_fixed(
            rng, model, fixed_values, fixed_indices, discrete_indices
        )
        
        # 2. If we have continuous parameters, optimize them
        if isempty(continuous_indices)
            # Store the results
            model.starting_points = fill(model.link(bestparams), ndraws)
            logposts = fill(bestlogpost, ndraws)
        else
            # Optimize continuous parameters while keeping discrete and fixed parameters constant
            # De-duplicate in cases where we have *fixed* values provided for discrete variables
            combined_fixed_indices = vcat(discrete_indices, fixed_indices)
            combined_fixed_values = vcat(bestparams[discrete_indices], fixed_values)
            d = Dict(zip(combined_fixed_indices,combined_fixed_values))
            combined_fixed_indices = sort(collect(keys(d)))
            combined_fixed_values = map(k->getindex(d,k), combined_fixed_indices)
            
            # bestparams, bestlogpost = optimize_continuous_params(
            #     rng, model, bestparams, combined_fixed_values, combined_fixed_indices, continuous_indices;
            #     verbosity
            # )

            logposts = optimization_and_pathfinder_with_fixed(
                rng, model, combined_fixed_values, combined_fixed_indices, variable_indices;
                nruns, ntries, ndraws, verbosity, pathfinder_autodiff, use_pathfinder
            )
        end
        
        
    else
        # Can use global optimization followed by pathfinder
        logposts = optimization_and_pathfinder_with_fixed(
            rng, model, fixed_values, fixed_indices, variable_indices;
            nruns, ntries, ndraws, verbosity, pathfinder_autodiff, use_pathfinder
        )
    end
    stop_time = fill(time(), 1)
    
    starting_point_chain = _startingpoints2chain(model)

    # Store meta data, including flag that this was sampled just from pathfinder,
    # not an mcmc
    starting_point_chain_with_info = MCMCChains.setinfo(
        starting_point_chain,
        (;
            start_time,
            stop_time,
            model_name=Symbol("$(model.system.name)-init"),
            corrections=model.system.corrections,
            observing_geometry=model.system.observing_geometry,
            barycentric_lighttime=model.system.barycentric_lighttime,
            sampler="pathfinder"
        )
    )

    return starting_point_chain_with_info
end


"""
    startingpoints!(model::LogDensityModel, point::NamedTuple; ndraws=1000)
    startingpoints!(model::LogDensityModel, point1::NamedTuple, point2::NamedTuple, ...)

Set the model's starting points to exactly the values you provide, instead of having
[`initialize!`](@ref) choose them by global optimization and pathfinder.

Each `point` is a named tuple in the *natural* (constrained) parameter space, with the same
shape as the optional second argument of `initialize!` — system variables at the top level,
body variables under `bodies`, and observation variables under `observations`. Unlike
`initialize!`, which takes a partial named tuple as a guess and searches for the rest,
`startingpoints!` needs a value for **every** free variable in the model, since it is
setting a complete starting point rather than seeding a search. Each point is transformed
into the unconstrained space the sampler works in (via `model.link`) before being stored.

Given a single point — the common case — every starting point is set to that same value:
`model.starting_points = fill(mapped_point, ndraws)`. Given several points, one starting
point is stored per named tuple, in the order given.

Returns an `MCMCChains.Chains` of the starting points, as `initialize!` does, so you can
inspect what was set.

!!! note "Effect on the mass matrix"
    `octofit` estimates the *initial* mass matrix from the spread of `model.starting_points`
    (`cov` over the stored points). Identical starting points have no spread, so with a
    single point that estimate is not positive definite and the sampler falls back to its
    `1e-8 * I` diagonal metric, which warmup then adapts from scratch. With the default 1000
    adaptation steps that recovers fine, but if you have several plausible points, passing
    them all gives warmup a better metric to start from.

Example:
```julia
startingpoints!(model, (;
    M=1.05,
    plx=50.0,
    bodies=(;
        b=(;
            a=5.0,
            e=0.3,
            i=0.6,
            ω=1.2,
            Ω=2.4,
            θ=0.8,
        )
    ),
))

chain = octofit(model)
```

See also [`initialize!`](@ref).
"""
function startingpoints!(
    model::LogDensityModel,
    points::NamedTuple...;
    ndraws::Int=1000,
    verbosity::Int=1,
)
    if isempty(points)
        error("Provide at least one starting point, e.g. `startingpoints!(model, (; M_tot=1.05, plx=50.0, bodies=(; b=(; a=5.0, ...))))`.")
    end
    if ndraws < 2
        error("`ndraws` must be at least 2; the initial mass matrix is estimated from the spread of the starting points.")
    end

    θs = map(point -> _complete_point_from_nt(model, point), points)

    # Transform into the unconstrained space the sampler consumes, preserving the
    # element types of a prior draw so that discrete variables are not promoted to
    # Float64 (the same invariant `initialize!` maintains).
    s = model.sample_priors(Random.default_rng())
    θ_ts = map(θ -> convert.(typeof.(s), model.link(θ)), θs)

    if length(θ_ts) == 1
        model.starting_points = fill(only(θ_ts), ndraws)
    else
        model.starting_points = collect(θ_ts)
    end

    if verbosity > 0
        logposts = map(model.ℓπcallback, θ_ts)
        if !all(isfinite, logposts)
            @warn "Some starting points have a non-finite log-posterior density; sampling from them will likely fail. Check that the values are inside the support of your priors." logposts
        elseif verbosity > 1
            @info "Starting points set manually" points=length(model.starting_points) logpost_range=extrema(logposts)
        end
    end

    start_time = fill(time(), 1)
    stop_time = fill(time(), 1)
    return MCMCChains.setinfo(
        _startingpoints2chain(model),
        (;
            start_time,
            stop_time,
            model_name=Symbol("$(model.system.name)-init"),
            corrections=model.system.corrections,
            observing_geometry=model.system.observing_geometry,
            barycentric_lighttime=model.system.barycentric_lighttime,
            sampler="manual"
        )
    )
end
export startingpoints!

"""
Build a complete flat parameter vector, in the natural (constrained) space, from a named
tuple covering every free variable of the model. Errors — naming what is missing — if the
named tuple is only partial.
"""
function _complete_point_from_nt(model::LogDensityModel, point::NamedTuple)
    values, indices = extract_fixed_params(model, point)

    # Start from a prior draw purely as a correctly-typed, correctly-sized template;
    # every entry is overwritten below, or we error.
    θ = collect(model.sample_priors(Random.default_rng()))
    covered = falses(model.D)
    for (i, idx) in enumerate(indices)
        val = values[i]
        if val isa Number
            θ[idx] = val
            covered[idx] = true
        else
            span = idx:(idx+length(val)-1)
            θ[span] .= val
            covered[span] .= true
        end
    end

    if !all(covered)
        names = _flat_param_names(model)
        missing_names = map(findall(!, covered)) do i
            isnothing(names[i]) ? "(unnamed free variable #$i)" : names[i]
        end
        error(
            "`startingpoints!` sets a complete starting point, so it needs a value for " *
            "every free variable in the model. $(length(missing_names)) of $(model.D) " *
            "are missing: $(join(missing_names, ", ")). If you meant to pin only some " *
            "variables and let the initializer choose the rest, use " *
            "`initialize!(model, point)` instead."
        )
    end

    return θ
end

"""
Map each index of the flat parameter vector back to a dotted name like `bodies.b.a`, for
error messages. Reads the layout from [`_prior_slots`](@ref) rather than matching sentinel
values, for the same reason `extract_fixed_params` does; indices that cannot be named are
left as `nothing`.
"""
function _flat_param_names(model::LogDensityModel)
    names = Vector{Union{Nothing,String}}(nothing, model.D)
    for (group, owner, key, span) in _prior_slots(model.system)
        base = group === :system ? String(key) : "$group.$owner.$key"
        for (k, i) in enumerate(span)
            checkbounds(Bool, names, i) || continue
            names[i] = length(span) == 1 ? base : "$base[$k]"
        end
    end
    return names
end


"""
    extract_fixed_params(model, partial_nt) -> (values, indices)

Resolve a partial, nested override named tuple into flat parameter-vector
indices and the values to write there. Supports system variables at the top
level, node variables under `bodies=`, and observation variables under
`observations=`.

The layout comes from [`_prior_slots`](@ref), which computes it exactly, in
the order `make_arr2nt` consumes it. It used to be recovered by *sentinel
matching* — drawing from the priors, reading the value the nested named tuple
showed for a variable, and searching the flat vector for an entry equal to it.
That picks the wrong index whenever two free variables happen to draw the same
number, and it cannot address one element of a vector-valued prior at all. The
same fix was already made for the completeness-mapping overrides; this is the
`initialize!` / `startingpoints!` half of it.
"""
function extract_fixed_params(model, partial_nt)
    fixed_values = Any[]
    fixed_indices = Int[]
    isnothing(partial_nt) && return fixed_values, fixed_indices

    sys = model.system
    slots = _prior_slots(sys)

    function slotnames()
        join(map(slots) do (group, owner, key, _)
            group === :system ? String(key) : "$group.$owner.$key"
        end, ", ")
    end

    function push_slot!(group::Symbol, owner::Symbol, key::Symbol, val)
        idx = findfirst(s -> s[1] === group && s[2] === owner && s[3] === key, slots)
        if isnothing(idx)
            path = group === :system ? String(key) : "$group.$owner.$key"
            error("Could not find free parameter `$path` in this model. Only variables " *
                  "declared with `~` can be fixed or used as a starting point — a " *
                  "derived variable (declared with `=`) is computed from them, and a " *
                  "composite prior such as `Ω ~ UniformCircular()` is addressed through " *
                  "its components (`Ωx`, `Ωy`). Free variables of this model: $(slotnames()).")
        end
        span = slots[idx][4]
        if val isa Number
            length(span) == 1 || error(
                "`$key` is a vector-valued prior of length $(length(span)); supply a " *
                "collection of that length, not a scalar.")
            push!(fixed_values, val)
            push!(fixed_indices, first(span))
        else
            length(val) == length(span) || error(
                "`$key` occupies $(length(span)) parameter slots but $(length(val)) " *
                "values were supplied.")
            for (k, i) in enumerate(span)
                push!(fixed_values, val[k])
                push!(fixed_indices, i)
            end
        end
        return nothing
    end

    # Observation names are normalized (`"NIRISS-AMI"` -> `:NIRISS_AMI`) in the
    # model, so accept either spelling from the caller. Also accept the
    # `<obsname>_<var>` chain-column spelling, which is what people read off a
    # `describe(chain)` listing.
    function push_obs_slot!(obs_name::Symbol, var_name::Symbol, val)
        normalized = Symbol(normalizename(string(obs_name)))
        candidates = (
            (normalized, var_name),
            (obs_name, var_name),
            (normalized, Symbol(string(normalized), "_", var_name)),
        )
        for (owner, key) in candidates
            if any(s -> s[1] === :observations && s[2] === owner && s[3] === key, slots)
                return push_slot!(:observations, owner, key, val)
            end
        end
        avail = join([("$(s[2]).$(s[3])") for s in slots if s[1] === :observations], ", ")
        error("Could not find observation variable `$var_name` for observation " *
              "`$obs_name` (normalized: `$normalized`). Free observation variables in " *
              "this model: $(isempty(avail) ? "none" : avail).")
    end

    for name in propertynames(partial_nt)
        val = getproperty(partial_nt, name)
        if name === :planets
            error("""
            Parameters are nested under `bodies`, not `planets`, in v9:

                initialize!(model, (; plx=24.4, bodies=(; b=(; a=1.5, e=0.1))))

            (`planets` became `bodies` when observations stopped living under a
            companion; the host star is a body like any other.)
            """)
        elseif name === :bodies
            val isa NamedTuple || error("`bodies` must be a NamedTuple of per-body NamedTuples, got $(typeof(val)).")
            for owner in propertynames(val)
                sub = getproperty(val, owner)
                sub isa NamedTuple || error("Expected variables for body `$owner` to be a NamedTuple, got $(typeof(sub)).")
                for key in propertynames(sub)
                    push_slot!(:bodies, owner, key, getproperty(sub, key))
                end
            end
        elseif name === :observations
            val isa NamedTuple || error("`observations` must be a NamedTuple of per-observation NamedTuples, got $(typeof(val)).")
            for obs_name in propertynames(val)
                sub = getproperty(val, obs_name)
                sub isa NamedTuple || error("Expected observation variables for `$obs_name` to be a NamedTuple, got $(typeof(sub)).")
                for key in propertynames(sub)
                    push_obs_slot!(obs_name, key, getproperty(sub, key))
                end
            end
        else
            push_slot!(:system, :system, name, val)
        end
    end

    return fixed_values, fixed_indices
end

"""
Sample from priors with fixed parameters.
"""
function guess_starting_position_with_fixed(
    rng, model, fixed_values, fixed_indices, discrete_indices=Int[];
    N=10_000, 
)
    # Sample parameters with fixed values inserted
    function sample_with_fixed()
        params = collect(model.sample_priors(rng))
        # Insert fixed values
        for (i, idx) in enumerate(fixed_indices)
            val = fixed_values[i]
            if val isa Number
                params[idx] = val
            else
                params[idx:(idx+length(val)-1)] .= val
            end
        end
        return params
    end
    
    # Initialize with a valid sample
    bestparams = sample_with_fixed()
    params_t = model.link(bestparams)
    bestlogpost = model.ℓπcallback(params_t)
    
    # Sample and keep the best
    for _ in 1:N
        params = sample_with_fixed()
        params_t = model.link(params)
        logpost = model.ℓπcallback(params_t)
        
       
        if logpost > bestlogpost
            bestlogpost = logpost
            bestparams = params
        end
    end
    
    return bestparams, bestlogpost
end

# The random number generator to hand to Pathfinder.
#
# Pathfinder 0.10 gives each path its own generator by calling `copy(rng)`, which
# not every `AbstractRNG` supports. `octofit_pigeons` initializes the model with
# the `SplittableRandom` of a Pigeons replica, which has no `copy` method, so every
# such run fell back to a single starting point (#184). The standard library's
# generators are passed through untouched, so seeded runs are unaffected; any other
# is used to seed a `Xoshiro`.
_pathfinder_rng(rng::Union{Random.TaskLocalRNG,Random.Xoshiro,Random.MersenneTwister}) = rng
_pathfinder_rng(rng::Random.AbstractRNG) = Random.Xoshiro(rand(rng, UInt64))

# The backend `model` was built with.
autodiff_type(::LogDensityModel{D,Tℓπ,T∇ℓπ,TSys,TLink,TInvLink,TArr2nt,TPriSamp,ADType}) where {
    D,Tℓπ,T∇ℓπ,TSys,TLink,TInvLink,TArr2nt,TPriSamp,ADType} = ADType

"""
Run optimization and pathfinder with fixed parameters.
"""
function optimization_and_pathfinder_with_fixed(
    rng, model, fixed_values, fixed_indices, variable_indices;
    nruns=8, ntries=2, ndraws=1000, verbosity=1,
    pathfinder_autodiff=nothing,
    use_pathfinder=true,
)
    # First, identify which parameters are discrete vs continuous
    sample = model.sample_priors(rng)
    discrete_indices = findall(x -> x isa Integer, sample)
    # continuous_indices = findall(x -> x isa AbstractFloat, sample)
    
    # For BBO: keep all specified parameters fixed
    # For pathfinder: only keep discrete parameters fixed
    discrete_fixed_indices = intersect(fixed_indices, discrete_indices)
    # discrete_fixed_values = fixed_values[indexin(discrete_fixed_indices, fixed_indices)]
    
    if verbosity > 2
        n_freed = length(setdiff(fixed_indices, discrete_fixed_indices))
        @info "Parameter summary" total_fixed=length(fixed_indices) discrete_fixed=length(discrete_fixed_indices) continuous_free=n_freed
    end
    
    # Define conversion functions between reduced and full parameter spaces for BBO
    fixed_values_linked = zeros(model.D)
    fixed_values_linked[fixed_indices] .= fixed_values
    fixed_values_linked = model.link(fixed_values_linked)
    
    function reduced_to_full(reduced_params)
        full_params = zeros(model.D)
        # Fill in variable parameters
        for (i, idx) in enumerate(variable_indices)
            try
                full_params[idx] = reduced_params[i]
            catch err
                rethrow(err)
            end
        end
        # Fill in fixed parameters
        for (i, idx) in enumerate(fixed_indices)
            full_params[idx] = fixed_values_linked[idx]
        end
        return full_params
    end
    
    # Create wrapper callbacks for reduced parameter space during BBO
    function reduced_ℓπcallback(reduced_params)
        full_params = reduced_to_full(reduced_params)
        return model.ℓπcallback(full_params)
    end
    
    # function reduced_∇ℓπcallback(reduced_params)
    #     full_params = reduced_to_full(reduced_params)
        
    #     # Get full gradient
    #     logpost, full_grad = model.∇ℓπcallback(full_params)
        
    #     # Extract gradient components for variable parameters
    #     reduced_grad = full_grad[variable_indices]
        
    #     return logpost, reduced_grad
    # end

    # Get prior bounds for continuous parameters
    samples = stack(model.link.([model.sample_priors(rng) for _ in 1:10000]))
    lb_full = minimum(samples,dims=2)[:]
    ub_full = maximum(samples,dims=2)[:]
    
    # Extract bounds for continuous parameters
    lb = convert(Vector{Float64},lb_full[variable_indices])
    ub = convert(Vector{Float64},ub_full[variable_indices])

    reduced_initial_prime, bestlogpost = guess_starting_position_with_fixed(
        rng, model, fixed_values, fixed_indices, discrete_indices
    )
    reduced_initial = model.link(reduced_initial_prime)[variable_indices]
    if !isfinite(reduced_ℓπcallback(reduced_initial))
        opt_full = reduced_to_full(reduced_initial)
        LL = reduced_ℓπcallback(reduced_initial)
        @show opt_full model.invlink(opt_full) model.arr2nt(model.invlink(opt_full)) LL
        error("Starting point for global optimization is not finite; did you fix parameters to invalid values?")
    end
    
    if isempty(reduced_initial)
        opt_full = reduced_to_full(reduced_initial)
        model.starting_points = fill(opt_full, ndraws)
        initial_logpost = model.ℓπcallback(opt_full)
    else

        # Define optimization function for reduced parameters
        f = OptimizationFunction(
            (u, p) -> -reduced_ℓπcallback(u),
            # grad = (G, u, p) -> begin
            #     _, grad = reduced_∇ℓπcallback(u)
            #     G .= -grad  # Negate for minimization
            # end
        )
        
        if verbosity > 0
            @info "Starting values not provided for all parameters! Guessing starting point using global optimization:" num_params=length(variable_indices) num_fixed=length(fixed_indices)
        end

        # Set up and solve reduced optimization problem
        reduced_initial = convert(Vector{Float64}, reduced_initial)
        lb = convert(Vector{Float64}, lb)
        ub = convert(Vector{Float64}, ub)
        if !all(lb .< reduced_initial .< ub)
            @warn "The initial guess parameters fell outside the 0.00001 or 0.9999 quantile range of the priors, so global optimization search is disabled. Returning initial guess only, which may be far from the global mode."
            opt_full = reduced_to_full(reduced_initial)
            initial_logpost = model.ℓπcallback(opt_full)
        else
            prob = Optimization.OptimizationProblem(f, reduced_initial, nothing; lb, ub)
            Random.seed!(rand(rng, UInt64))
            sol = solve(prob, BBO_adaptive_de_rand_1_bin(), rel_tol=1e-3, maxiters=1_000_000, show_trace=verbosity>2, show_every=1000)

            verbosity > 2 && display(sol.original)
            
            # Convert solution to full parameter space
            opt_full = reduced_to_full(sol.u)
                    
            initial_logpost = -sol.objective
        end
        # Initialize starting points around optimum
        model.starting_points = fill(opt_full, ndraws)

        full_params = opt_full  # Use opt_full which is set in both branches
    end

    if !isfinite(initial_logpost)
        error("Could not find finite starting point")
    end
    
    if verbosity > 1
        @info "Found global maximum logpost" MAP=initial_logpost
        println(opt_full)
    end
    
    # -------------------------------------------------------------
    # For pathfinder: create new conversion functions that only fix discrete parameters
    # -------------------------------------------------------------
    
    local result_pf = nothing
    local draws_full = nothing
    
    if use_pathfinder
    
        # Determine which indices are free for pathfinder (all except discrete fixed params)
        pathfinder_fixed_indices = discrete_fixed_indices
        pathfinder_variable_indices = setdiff(1:model.D, pathfinder_fixed_indices)
        
        # Define a new reduced to full mapping for pathfinder
        pathfinder_fixed_values_linked = zeros(model.D)
        for (i, idx) in enumerate(discrete_fixed_indices)
            # Find the original index in the fixed_indices array
            orig_idx = findfirst(x -> x == idx, fixed_indices)
            if orig_idx !== nothing
                pathfinder_fixed_values_linked[idx] = fixed_values_linked[idx]
            end
        end
        
        function pathfinder_reduced_to_full(reduced_params)
            full_params = zeros(eltype(reduced_params), model.D)
            # Fill in variable parameters (which now include continuous fixed params)
            for (i, idx) in enumerate(pathfinder_variable_indices)
                full_params[idx] = reduced_params[i]
            end
            # Fill in only the discrete fixed parameters
            for idx in pathfinder_fixed_indices
                full_params[idx] = pathfinder_fixed_values_linked[idx]
            end
            return full_params
        end
        
        # Create new callback functions for pathfinder
        function pathfinder_ℓπcallback(reduced_params)
            full_params = pathfinder_reduced_to_full(reduced_params)
            return model.ℓπcallback(full_params)
        end
        
        # Define optimization function for pathfinder
        pathfinder_objective = (u, p) -> begin
            l = -pathfinder_ℓπcallback(u)
            if !isfinite(l)
                @warn "no finite " l maxlog=10
            end
            l
        end
        # Follow the backend the model was built with: a user who chose, say,
        # `AutoFiniteDiff` may have a likelihood that ForwardDiff cannot
        # differentiate at all (#178). Such a model has no discrete variables, so
        # nothing is masked out and its own gradient callback applies as it stands.
        #
        # A model with discrete variables has no gradient callback. They are held
        # fixed here, so ForwardDiff can be used for the rest.
        has_gradient = _gradorder(LogDensityProblems.capabilities(model)) > 0
        pathfinder_f = if !isnothing(pathfinder_autodiff)
            OptimizationFunction(pathfinder_objective, pathfinder_autodiff)
        elseif !has_gradient || autodiff_type(model) isa AutoForwardDiff
            OptimizationFunction(pathfinder_objective, AutoForwardDiff())
        else
            OptimizationFunction(pathfinder_objective; grad = (G, u, p) -> begin
                _, grad = model.∇ℓπcallback(u)
                G .= .-grad
            end)
        end
        
        # Convert the BBO optimum to pathfinder reduced space
        pathfinder_opt = zeros(length(pathfinder_variable_indices))
        for (i, idx) in enumerate(pathfinder_variable_indices)
            pathfinder_opt[i] = opt_full[idx]
        end
        

        try
            for i in 1:ntries
                verbosity >= 3 && @info "Starting multipathfinder run with only discrete parameters fixed" free_params=length(pathfinder_variable_indices) fixed_params=length(pathfinder_fixed_indices)
                
                errlogger = ConsoleLogger(stderr, verbosity >=3 ? Logging.Debug : Logging.Error)
                # v1 turned the inner threaded Kepler solve on here whenever the
                # outer pathfinder loop was serial (`nruns == 1`), so exactly one
                # level was threaded. v2 has no inner threading to hand back to,
                # so this now only costs: it would take `guess_starting_position`
                # down its serial path. Left as a no-op assignment rather than
                # deleted so the save/restore pairing stays visible if inner
                # threading returns. See model/codegen.jl.
                initial_mt = _kepsolve_use_threads[]

                # Generate initial values for pathfinder
                initial_vals = map(1:nruns) do _
                    x = pathfinder_opt

                    # take a random step away from the max like solution and aim for a drop in
                    # log like of about 200
                    target_drop=200.0 + 10randn(rng)
                    max_iter=20

                    d = randn(rng, length(x)) # Generate random unit vector
                    d = d / norm(d)
                    L₀ = pathfinder_ℓπcallback(x) # initial value
                    α_min, α_max = 0.0, 0.1 # Binary search for step size
                    # Expand upper bound if needed
                    while (L₀ - pathfinder_ℓπcallback(x + α_max * d) < target_drop) && (α_max < 1e6)
                        α_max *= 2.0
                    end
                    
                    new_x = x
                    for _ in 1:max_iter # Binary search - always same number of iterations
                        α_mid = (α_min + α_max) / 2.0
                        new_x = x + α_mid * d
                        drop = L₀ - pathfinder_ℓπcallback(new_x)
                        if drop < target_drop
                            α_min = α_mid
                        else
                            α_max = α_mid
                        end
                        new_x = new_x
                    end
                    return new_x
                end
                    
                result_pf, draws_full = with_logger(errlogger) do 
                    # Use pathfinder-specific reduced model
                    result_reduced = Pathfinder.multipathfinder(
                        pathfinder_f, ndraws;
                        nruns, init=initial_vals,
                        progress = verbosity > 1,
                        maxiters = 25_000,
                        reltol = 1e-6,
                        rng = _pathfinder_rng(rng),
                        ntries = 1,
                        # Keep this at 1. With ntasks > 1 the paths run concurrently
                        # against shared model/AD state and multipathfinder throws on
                        # every call (ForwardDiff: MethodError converting a Dual;
                        # FiniteDiff: NaN PSIS weights), which the catch block below
                        # then silently downgrades to the single BBO point. See #122.
                        ntasks = 1,
                        # ntasks = Threads.nthreads(),
                        optimizer = Pathfinder.Optim.BFGS(;
                            linesearch = Pathfinder.Optim.LineSearches.BackTracking(),
                            alphaguess = Pathfinder.Optim.LineSearches.InitialHagerZhang()
                        )
                    )
                    verbosity > 1 && @info "Done pathfinder"
                    
                    # Convert reduced pathfinder result to full space
                    draws_full = zeros(ndraws, model.D)
                    for j in 1:ndraws
                        draws_full[j, :] .= pathfinder_reduced_to_full(result_reduced.draws[:, j])
                    end
                    
                    return result_reduced, draws_full
                end
                
                _kepsolve_use_threads[] = initial_mt
                
                # Check pareto shape diagnostic
                if result_pf.psis_result.pareto_shape > 3
                    verbosity > 3 && display(result_pf)
                    verbosity >= 4 && display(result_pf.psis_result)
                    i < ntries && verbosity > 2 && @warn "Restarting pathfinder from new starting points" i
                    continue
                end
                
                verbosity >= 3 && @info "Pathfinder complete"
                verbosity > 2 && display(result_pf)
                break
            end
        catch err
            err isa InterruptException && rethrow()
            # The whole error with its traceback, not just `$err`: a fallback
            # reported without one could not be diagnosed (#184).
            @warn(
                "Pathfinder failed. Every starting point will be set to the result of the " *
                "global optimization instead. Sampling can still proceed, but it starts " *
                "without an estimate of the posterior's shape.",
                pathfinder_version = pkgversion(Pathfinder),
                autodiff = something(pathfinder_autodiff, autodiff_type(model)),
                exception = (err, catch_backtrace()),
            )
        end
    end
    
    # Use pathfinder results if available
    if !isnothing(result_pf) && !isnothing(draws_full)
        verbosity > 2 && @info "Saving starting positions"
        model.starting_points = collect.(eachrow(draws_full))
    end
    
    # Calculate log posterior for starting points
    logposts = model.ℓπcallback.(model.starting_points)
    
    # Check if pathfinder produced good results
    if maximum(logposts) < initial_logpost - 20
        if verbosity >= 1
            @warn "Pathfinder produced samples with log-likelihood 20 worse than global max. Will just initialize at global max." logpost_range=extrema(logposts) mean_logpost=mean(logposts) initial_logpost
        end
        model.starting_points = fill(opt_full, ndraws)
        logposts = fill(initial_logpost, ndraws)
    else
        if verbosity >= 1
            @info "Found sample of initial positions" logpost_range=extrema(logposts) mean_logpost=mean(logposts)
        end
    end

    # Ensure discrete variables are still discrete (not promited to Float64)
    s = model.sample_priors(rng)
    model.starting_points = map(model.starting_points) do θ
        convert.(typeof.(s), θ)
    end
    
    return logposts
end


default_initializer! = initialize!
export initialize!


