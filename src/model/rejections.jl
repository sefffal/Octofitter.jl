# ---------------------------------------------------
# Rejected proposals: which failures score -Inf, and how the user hears of it
#
# A log-density evaluation can throw for two very different reasons.
#
#   * The *proposal* is outside the region where the model is defined: `asin`
#     of 1.2, `e == 1`, a mass that overflowed. The density there is zero, so
#     the evaluation returns -Inf and the sampler moves on.
#   * The *model* is wrong: a typo, a missing method, an index out of range.
#     That must stop the run with its own traceback, whichever branch it is on.
#
# `_is_domain_failure` is the whole distinction, and it goes by exception type.
# Type alone cannot tell a deliberate domain edge from a sign error inside a
# `sqrt`, so rejecting is never silent: every rejection is tallied here by
# where it was thrown, samplers print the tally when they finish, and
# `LogDensityModel` runs a batch of prior draws first (`_check_prior_draws`).
# That check matters most for a bug on one branch of an `if`: a sampler
# avoids a region it is told has zero density, so the run itself may reject
# next to nothing while the prior draws show the hole plainly.
# ---------------------------------------------------

"""
    _is_domain_failure(err) -> Bool

Whether a failure to evaluate the model is a property of *this* proposal
rather than of the model.

The distinction matters because the two want opposite handling. A domain
failure is routine and expected: a sampler that explores the whole prior — and
a parallel-tempering scheme's hot chains most of all — will reach parameters
that are simply not orbits. `e == 1` exactly; a mass that overflows to `Inf`
because the inverse of a bounded-below transform is `lower + exp(y)` and `y`
got large; a derived `a` that came out negative. The density there is zero, the
proposal is rejected, and that is the sampler working, not misbehaving.

Anything else is a model or code defect and propagates.

`PlanetOrbits.OrbitDomainError` is thrown deliberately for exactly this class;
`DomainError` is included because it is Base's name for the same thing (`√` of
a negative derived quantity, `acos` outside [-1, 1]). It is also how a model
asks for a rejection on purpose: `throw(DomainError(x, "off the grid"))`.
"""
_is_domain_failure(err) = err isa PlanetOrbits.OrbitDomainError || err isa DomainError

# --- tally --------------------------------------------------------------------

# One distinct way of being rejected: same stage, exception type and throw site.
mutable struct RejectionKind
    const site::Symbol         # :variables, :orbits or :likelihood
    const err::Any
    const bt::Vector
    count::Int
end

# Evaluations are counted on the hot path, so they are striped over padded
# cells to keep threads off each other's cache lines. The increment is atomic:
# the stripe is only a hint, since a task may migrate and thread ids exceed
# `nthreads()` when there is an interactive pool.
mutable struct PaddedCounter
    @atomic n::Int
    const pad::NTuple{15,Int}
end
PaddedCounter() = PaddedCounter(0, ntuple(_ -> 0, 15))
const _N_STRIPES = 64

const _MAX_REJECTION_KINDS = 32

struct RejectionLog
    evaluations::Vector{PaddedCounter}
    kinds::Dict{UInt,RejectionKind}
    other::Base.RefValue{Int}   # rejections past `_MAX_REJECTION_KINDS`
    lock::ReentrantLock
end
RejectionLog() = RejectionLog([PaddedCounter() for _ in 1:_N_STRIPES],
    Dict{UInt,RejectionKind}(), Ref(0), ReentrantLock())

# Process-wide rather than per model, so that it needs no handle inside the
# generated functions and covers the reference model of a tempered run too.
# Samplers reset it when they start.
const REJECTIONS = RejectionLog()

@inline function _count_evaluation!(log::RejectionLog=REJECTIONS)
    cell = @inbounds log.evaluations[mod1(Threads.threadid(), _N_STRIPES)]
    @atomic :monotonic cell.n += 1
    return nothing
end

function _reset_rejections!(log::RejectionLog=REJECTIONS)
    @lock log.lock begin
        for cell in log.evaluations
            @atomic cell.n = 0
        end
        empty!(log.kinds)
        log.other[] = 0
    end
    return nothing
end

# Keyed on the raw instruction pointers nearest the throw: no symbol lookup, so
# it is cheap enough to do on every rejection. One source line can own several
# keys (the value and gradient specializations); `_summarize` merges them.
function _record_rejection!(log::RejectionLog, site::Symbol, @nospecialize(err), bt::Vector)
    key = hash(site, hash(typeof(err), hash(@view bt[1:min(end, 8)])))
    @lock log.lock begin
        kind = get(log.kinds, key, nothing)
        if !isnothing(kind)
            kind.count += 1
        elseif length(log.kinds) < _MAX_REJECTION_KINDS
            log.kinds[key] = RejectionKind(site, err, bt, 1)
        else
            log.other[] += 1
        end
    end
    return nothing
end

"""
    _reject_or_rethrow(site, err)

Call from a `catch` block during a log-density evaluation. Rethrows anything
that is not a domain failure, with its original backtrace; records a domain
failure, after which the caller returns -Inf.
"""
@noinline function _reject_or_rethrow(site::Symbol, @nospecialize(err);
                                      domain::Bool=_is_domain_failure(err))
    domain || rethrow()
    bt = catch_backtrace()
    @debug "Parameters outside the domain where the model is defined; scoring -Inf" site exception = (err, bt)
    _record_rejection!(REJECTIONS, site, err, bt)
    return nothing
end

# --- reporting ----------------------------------------------------------------

# File name given to the line number node in front of each derived variable's
# expression (see `_emit_namespace`), so a stack trace names the variable.
const _VARIABLE_FILE_PREFIX = "@variables "

_inbase(f) = (s = string(f.file); startswith(s, "./") || !isnothing(findfirst("/stdlib/", s)))

# The most useful one-line answer to "where": the variable if there is one,
# otherwise the first frame outside Base. (A derived variable written as a
# `begin` block carries its own line numbers, so that is a line of the user's.)
function _throw_location(site, st)
    site === :orbits && return "orbit construction"
    for f in st
        s = chopprefix(string(f.file), "./")   # Base adds this to a bare file name
        startswith(s, _VARIABLE_FILE_PREFIX) && return "variable `$(chopprefix(s, _VARIABLE_FILE_PREFIX))`"
    end
    for f in st
        _inbase(f) && continue
        at = "$(basename(string(f.file))):$(f.line)"
        return f.func === Symbol("macro expansion") ? at : "$(f.func) at $at"
    end
    return "unknown location"
end

function _render_kind(kind::RejectionKind)
    st = stacktrace(kind.bt)
    # Everything below the generated function is the sampler, with very long types.
    cut = findfirst(f -> occursin("RuntimeGeneratedFunctions", string(f.file)), st)
    shown = isnothing(cut) ? st : st[1:cut-1]
    return (; site=kind.site, count=kind.count,
        error=replace(strip(sprint(showerror, kind.err)), r"\s*\n\s*" => " "),
        type=string(nameof(typeof(kind.err))),
        location=_throw_location(kind.site, st),
        traceback=sprint(showerror, kind.err, shown))
end

# Plain numbers and strings, so that worker processes can send it back.
function _summarize(log::RejectionLog=REJECTIONS)
    kinds, other = @lock log.lock (
        [RejectionKind(k.site, k.err, k.bt, k.count) for k in values(log.kinds)], log.other[])
    return _merge_summaries([(;
        evaluations=sum(cell -> (@atomic cell.n), log.evaluations),
        rejected=sum(k -> k.count, kinds; init=0) + other,
        kinds=map(_render_kind, kinds))])
end

function _merge_summaries(summaries)
    merged = Dict{Any,Any}()
    for s in summaries, k in s.kinds
        id = (k.site, k.type, k.location)
        merged[id] = haskey(merged, id) ? merge(merged[id], (; count=merged[id].count + k.count)) : k
    end
    return (;
        evaluations=sum(s -> s.evaluations, summaries; init=0),
        rejected=sum(s -> s.rejected, summaries; init=0),
        kinds=sort!(collect(values(merged)); by=k -> k.count, rev=true))
end

# Worker processes of a tempered run: each leaves its summary in `dir` when it
# exits, and the parent adds them up.
function _write_rejections(dir)
    s = _summarize()
    open(joinpath(dir, "rejections-$(getpid()).toml"), "w") do io
        TOML.print(io, Dict("evaluations" => s.evaluations, "rejected" => s.rejected,
            "kinds" => [Dict(string(k) => v isa Symbol ? string(v) : v for (k, v) in pairs(kind))
                        for kind in s.kinds]))
    end
end
function _read_rejections(dir)
    files = filter(endswith(".toml"), readdir(dir; join=true))
    return _merge_summaries(map(files) do f
        d = TOML.parsefile(f)
        (; evaluations=d["evaluations"], rejected=d["rejected"],
           kinds=[(; site=Symbol(k["site"]), count=k["count"], error=k["error"],
                     type=k["type"], location=k["location"], traceback=k["traceback"])
                  for k in d["kinds"]])
    end)
end

const _LAST_REJECTIONS = Ref{Any}(nothing)

"""
    Octofitter.rejection_summary()

What the most recent sampling run in this session rejected for being outside
the model's domain, as `(; evaluations, rejected, kinds)`. Each entry of
`kinds` has a `count`, the `location` it was thrown from (usually the name of a
derived variable), the `error`, and the first `traceback` seen:

    for k in Octofitter.rejection_summary().kinds
        println(k.count, " × ", k.location); println(k.traceback)
    end

`nothing` if no sampler has run yet.
"""
rejection_summary() = _LAST_REJECTIONS[]

"""
Fraction of log-density evaluations rejected as out of domain above which a
sampler's closing report is a warning, with tracebacks, instead of a one-line
note.
"""
const REJECTION_WARN_FRACTION = Ref(0.1)

_kind_lines(kinds; n=5) = join(
    ("    $(k.count) × $(k.location): $(first(k.error, 160))" for k in Iterators.take(kinds, n)), "\n")
_kind_tracebacks(kinds; n=3) = join((k.traceback for k in Iterators.take(kinds, n)), "\n\n")
_percent(k, n) = string(round(100k / max(n, 1), sigdigits=2), "%")

# Called by a sampler when it finishes.
function _report_rejections(summary=_summarize(); verbosity::Int=1)
    _LAST_REJECTIONS[] = summary
    (summary.rejected == 0 || verbosity < 1) && return summary
    frac = summary.rejected / max(summary.evaluations, 1)
    head = "$(summary.rejected) of $(summary.evaluations) log-density evaluations " *
        "($(_percent(summary.rejected, summary.evaluations))) fell outside the model's " *
        "domain and were rejected (scored -Inf):\n" * _kind_lines(summary.kinds)
    if frac > REJECTION_WARN_FRACTION[]
        @warn head * "\nThe posterior is zero wherever this happens. If you did not mean to " *
            "exclude that region, check the expressions above. First occurrence of each:\n\n" *
            _kind_tracebacks(summary.kinds)
    else
        @info head * "\nThis is normal if those are real limits of the model. " *
            "`Octofitter.rejection_summary()` has the tracebacks."
    end
    return summary
end

"""
    _draw_in_domain(rng, sample_priors, arr2nt; tries=1000)

A prior draw whose derived variables can be computed, for callers that only
need an example of a resolved parameter set. Consumes exactly one draw unless
that one is outside the model's domain. Throws the domain failure itself if
`tries` draws all have one.
"""
function _draw_in_domain(rng, sample_priors, arr2nt; tries::Int=1000)
    for _ in 1:tries-1
        θ = sample_priors(rng)
        try
            arr2nt(θ)
            return θ
        catch err
            _is_domain_failure(err) || rethrow()
        end
    end
    θ = sample_priors(rng)
    try
        arr2nt(θ)
    catch err
        _is_domain_failure(err) &&
            @error "None of $tries draws from the priors are inside the model's domain; the error follows."
        rethrow()
    end
    return θ
end

# PlanetOrbits ≤ 1.1 reports a parallax of exactly zero with a plain
# `ErrorException`, though it is a property of the draw: the inverse transform
# of a parallax bounded below by 0 underflows to 0 in a tempered run's hot
# chains.
_is_zero_parallax(err, θ) = err isa ErrorException && hasproperty(θ, :plx) &&
    θ.plx isa Number && iszero(ForwardDiff.value(θ.plx))
