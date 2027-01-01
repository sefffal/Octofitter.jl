# ---------------------------------------------------
# Chain and model serialization
#
# `savechain` / `loadchain`.
#
# Chains are stored as a FITS binary table so that the samples and the run's
# metadata travel in one file. Unicode parameter names (`b_Ω`, `c_ω`) are not
# legal FITS column names, so the columns are titled with their LaTeX spellings
# and the exact names are kept beside them in a table of their own. Reading a
# name back out of its LaTeX is lossy: `gp_η₁` came back as `gp_η_1`, and no
# plot could find it (#62).
#
# Two things exist here to stop a silent failure, and should not be dropped:
#
#   - **The format stamp (`OCTOFMT`).** A chain is just named columns, so a
#     file written against a different model surface loads perfectly happily.
#     The mismatch only bites later: `mcmcchain2result` looks each parameter up
#     by name and substitutes `missing` for anything it cannot find. The stamp
#     is what lets `loadchain` say so plainly.
#   - **`checkchain(model, chain)`**, which asserts the actual model↔chain
#     agreement and is what `loadchain(fname; model)` calls for you.
#
# The section map (`:parameters` vs `:internals`) is saved too — without it a
# reloaded chain comes back with `tree_depth` and `numerical_error`
# masquerading as model parameters, in `describe`, in corner plots, and in
# anything that iterates `keys(chain)`.
# ---------------------------------------------------

using Latexify, MathTeXEngine

using FITSIO

"""
Version of the Octofitter FITS chain layout written by [`savechain`](@ref).

  - **1** — v8 (implicit; those files carry no stamp at all). Two HDUs: an
    empty primary carrying `chain-info` cards, and the sample table. Column
    names follow v8's three-level naming for planet-owned observations.
  - **2** — v2. Adds `OCTOFMT`/`OCTOVER` cards to the primary header and a
    third HDU holding the chain's section map.
  - **3** — v9.2. Adds an `OCTONAMES` HDU holding each column's exact name, so
    that Unicode names survive the round trip.

A v9 reader loads a v8 file (with a warning); a v8 reader loads a v9 file,
since the extra HDU and cards are additive.
"""
const CHAIN_FORMAT_VERSION = 3

# --- header value marshalling -------------------------------------------------

# FITS header values are numbers, booleans or short ASCII strings. `chain.info`
# is none of those in general: a NUTS run stores `samples_transformed` (one
# entry per draw), an adaptor, and a metric.
#
# v1 handled that with `filter(isascii, string(x)[1:min(255,end)])`, which has
# two problems. It builds the *entire* string first — for a 10k-draw chain
# that is tens of megabytes of formatting to keep 255 bytes of it — and
# `String` slicing is by byte, so a multi-byte character straddling byte 255
# throws `StringIndexError` from inside `savechain`. Summarising containers by
# type and size avoids both. Nothing reads these cards back as values; they
# exist so a human can see what produced the file.
_hdrval(x::Number) = x
_hdrval(x::Bool) = x
_hdrval(::Nothing) = nothing
_hdrval(x::AbstractString) = _ascii_trunc(String(x))
_hdrval(x::Symbol) = _ascii_trunc(String(x))
_hdrval(@nospecialize x) = _ascii_trunc(_hdrsummary(x))

_hdrsummary(x::AbstractArray) = string(typeof(x), size(x))
function _hdrsummary(@nospecialize x)
    io = IOBuffer()
    try
        show(IOContext(io, :limit => true, :compact => true), x)
    catch
        print(io, typeof(x))
    end
    return String(take!(io))
end

function _ascii_trunc(s::AbstractString, n::Int=255)
    t = filter(isascii, s)
    return length(t) <= n ? t : first(t, n)
end

# Numeric vectors are expanded across `<key>_1`, `<key>_2`, … cards, which is
# how v1 round-tripped them and how `loadchain` reassembles them. The cap is
# new: an unlucky `info` entry would otherwise write one card per element and
# produce a header larger than the data.
const _HDR_ARRAY_MAX = 1024

"""
    savechain("saved-chain.fits", chain)

Save an `MCMCChains.Chains` to a FITS binary table, together with the run
metadata in `chain.info` and the chain's section map.

FITS column names have to be ASCII, so Unicode parameter names are written as
their LaTeX spellings. The exact names are stored too, and [`loadchain`](@ref)
restores them.
"""
function savechain(fname, chain::MCMCChains.Chains)
    tbl = Table(chain)
    FITS(fname, "w") do fits
        # Format stamp first, so it is near the top of the header when a human
        # runs `fitsheader` on the file.
        ks = String["OCTOFMT", "OCTOVER"]
        vals = Any[CHAIN_FORMAT_VERSION, OCTO_VERSION_STR]
        comments = String["octo-chainfmt", "octo-chainfmt"]

        info = chain.info
        for k in keys(info)
            v = info[k]
            if v isa AbstractArray{<:Number}
                n = length(v)
                if n > _HDR_ARRAY_MAX
                    @warn "chain.info[:$k] has $n elements; storing a summary instead of expanding it into header cards." maxlog = 1
                    push!(ks, string(k)); push!(vals, _hdrval(v)); push!(comments, "chain-info")
                    continue
                end
                # The marker tells `loadchain` to go looking for the elements.
                push!(ks, string(k)); push!(vals, "ARRAY"); push!(comments, "chain-info")
                for (i, el) in enumerate(v)
                    push!(ks, "$(k)_$i"); push!(vals, el); push!(comments, "chain-info")
                end
            else
                push!(ks, string(k)); push!(vals, _hdrval(v)); push!(comments, "chain-info")
            end
        end

        write(fits, zeros(1, 1), header=FITSHeader(ks, vals, comments))

        # Take the titles from the table itself rather than assembling them
        # from `keys(chain)` separately: the two orders have to agree, and
        # deriving both from one source is the only way to be sure they do.
        coltitles = collect(propertynames(tbl))
        titles = _coltitles_serialize(string.(coltitles))
        write(
            fits,
            titles,
            [collect(getproperty(tbl, k)) for k in coltitles];
            hdutype=FITSIO.TableHDU,
        )

        # Section map. `Chains` keeps it as a NamedTuple of name vectors;
        # anything not listed here loads back as `:parameters`, which is the
        # default, so only the other sections need storing.
        secnames = String[]
        secmembers = String[]
        for section in keys(chain.name_map)
            section === :parameters && continue
            for nm in chain.name_map[section]
                push!(secnames, titles[findfirst(==(nm), coltitles)])
                push!(secmembers, String(section))
            end
        end
        if !isempty(secnames)
            write(fits, ["name", "section"], Any[secnames, secmembers];
                hdutype=FITSIO.TableHDU, name="OCTOSECTIONS")
        end

        # After the section map, which older readers look for in HDU 3.
        write(fits, ["title", "escaped_name"],
            Any[titles, _name_escape.(string.(coltitles))];
            hdutype=FITSIO.TableHDU, name="OCTONAMES")
    end
    return fname
end

_coltitle_serialize(title::AbstractString) =
    all(isascii, title) ? String(title) : String(latexify(title))

# The LaTeX spelling where it makes a usable title, else the column's number.
# Usable is: ASCII (some symbols have no LaTeX command and pass through as they
# are); short enough for one FITS header card, which would cut it off; and not
# already taken, since the second of two equal titles reads back the first
# column's data.
function _coltitles_serialize(names)
    titles = String[]
    for (i, nm) in enumerate(names)
        title = _coltitle_serialize(nm)
        usable = isascii(title) && length(title) <= 68 && !(title in titles)
        push!(titles, usable ? title : "column_$i")
    end
    return titles
end

# A parameter name in reversible ASCII: `gp_η₁` ↔ `gp_\u{3b7}\u{2081}`.
_name_escape(name::AbstractString) = join(
    isascii(c) && c != '\\' ? c : "\\u{$(string(UInt32(c), base=16))}" for c in name)
_name_unescape(s::AbstractString) = replace(s,
    r"\\u\{[0-9a-f]+\}" => m -> string(Char(parse(UInt32, m[4:end-1], base=16))))

# Column title → exact parameter name. Files older than format 3 have no name
# table, and the best that can be done is to read the LaTeX back.
function _colname_map(fits, titles)
    for i in 3:length(fits)
        hdu = fits[i]
        hdu isa FITSIO.TableHDU || continue
        issubset(("title", "escaped_name"), FITSIO.colnames(hdu)) || continue
        return Dict{String,Symbol}(strip(t) => Symbol(_name_unescape(strip(n)))
            for (t, n) in zip(read(hdu, "title"), read(hdu, "escaped_name")))
    end
    return Dict{String,Symbol}(t => Symbol(coltitle_restorer(t)) for t in titles)
end

function coltitle_restorer(title::AbstractString)
    replacements = Pair{String,Char}[]
    for m in eachmatch(r"(\\[^\W_]+)", title)
        if !haskey(MathTeXEngine.command_definitions, m.captures[1])
            @error "Could not restore column" title m.captures[1]
            error()
        end
        push!(
            replacements,
            m.captures[1] =>
                Char(MathTeXEngine.command_definitions[m.captures[1]][1].args[1])
        )
    end
    replace(title, replacements..., '$' => "", '{' => "", '}' => "", "\\" => "")
end

"""
    loadchain("saved-chain.fits")
    loadchain("saved-chain.fits"; model)

Load an `MCMCChains.Chains` from a FITS binary table written by
[`savechain`](@ref).

Pass `model` to have the loaded chain checked against that model's parameter
list ([`checkchain`](@ref)) before it is returned. That is the check worth
doing: a chain and a model that disagree about a parameter's name do not
error, they silently produce `missing`.

Files written before Octofitter v9.2 did not record parameter names exactly, and
a name with Unicode subscripts comes back altered (`gp_η₁` as `gp_η_1`). Passing
`model` also repairs those names, since the model knows the right ones.

Files written by Octofitter v8 load, with a warning — their column names use
v8's `<planet>_<observation>_<variable>` spelling for observations that hung
off a companion, which no v9 model will match.
"""
function loadchain(fname; model=nothing)
    chn = FITS(fname) do fits
        tbl = Table(fits[2])
        titles = propertynames(tbl)
        colnames = _colname_map(fits, string.(titles))
        out = map(titles) do title
            colnames[string(title)] => getproperty(tbl, title)
        end
        input = Table(; out...)
        # Now we have the original table back with proper column names.

        # Convert back into MCMCChains. The saved table is one row per
        # (iteration, chain) pair; rebuild the (iters × params × chains) cube
        # by position in the *sorted unique* values rather than by using the
        # iteration number as an index directly. v1 did the latter, which
        # silently required chains numbered 1:n and iterations numbered 1:m —
        # a chain that had been thinned or sliced (`chain[501:end]`) wrote
        # fine and then threw `BoundsError` on load.
        iters = sort(unique(input.iteration))
        chainnos = sort(unique(input.chain))
        iterpos = Dict(v => i for (i, v) in enumerate(iters))
        chainpos = Dict(v => i for (i, v) in enumerate(chainnos))
        cols = setdiff(propertynames(input), (:iteration, :chain))
        T = typeof(sum(collect(first(input))))
        data = zeros(T, length(iters), length(cols), length(chainnos))
        seen = falses(length(iters), length(chainnos))
        for (j, key) in enumerate(cols)
            col = getproperty(input, key)
            for i in eachindex(input)
                data[iterpos[input.iteration[i]], j, chainpos[input.chain[i]]] = col[i]
            end
        end
        for i in eachindex(input)
            seen[iterpos[input.iteration[i]], chainpos[input.chain[i]]] = true
        end
        all(seen) || error(
            "$fname does not hold a rectangular chain: $(count(!, seen)) of " *
            "$(length(seen)) (iteration, chain) slots are missing. It may have been " *
            "written by something other than `savechain`, or truncated.")

        sectionmap = _read_sectionmap(fits, cols, colnames)
        chn = MCMCChains.Chains(data, cols, sectionmap)
        if iters != collect(1:length(iters))
            chn = MCMCChains.setrange(chn, iters)
        end

        # And restore metadata.
        h = read_header(fits[1])
        meta = Dict{Symbol,Any}()
        for k in keys(h)
            if get_comment(h, k) == "chain-info"
                if h[k] != "ARRAY"
                    meta[Symbol(lowercase(k))] = h[k]
                else
                    arrdat = []
                    i = 0
                    while true
                        i += 1
                        ki = "$(k)_$i"
                        if haskey(h, ki)
                            push!(arrdat, h[ki])
                        else
                            break
                        end
                    end
                    meta[Symbol(lowercase(k))] = identity.(arrdat)
                end
            end
        end
        fmt = haskey(h, "OCTOFMT") ? Int(h["OCTOFMT"]) : 1
        meta[:chainformat] = fmt
        if fmt < 2
            @warn """
            $fname was written by Octofitter v8 (no chain-format stamp).

            Its samples load unchanged, but its column names follow the v8 model
            surface: an observation attached to a companion was named
            `<planet>_<observation>_<variable>` (`b_GPI_jitter`), where v9 names it
            `<observation>_<variable>` (`GPI_jitter`) because observations are no
            longer owned by a body. Rebuilding parameters from this chain against a
            v9 model will silently yield `missing` for every such column — pass
            `model=` to `loadchain`, or call `Octofitter.checkchain(model, chain)`,
            to have that checked.
            """
        end
        return MCMCChains.setinfo(chn, NamedTuple(meta))
    end
    if model !== nothing
        # Later formats store the exact names, so there is nothing to repair.
        chn.info.chainformat < 3 && (chn = _repair_names(model, chn))
        checkchain(model, chn)
    end
    return chn
end

# Rename the columns of a pre-format-3 chain whose names were damaged by the
# LaTeX round trip, by putting each of the model's own names through the same
# round trip and looking for the result. Does nothing to a chain that already
# has the model's names.
function _repair_names(model, chn::MCMCChains.Chains)
    present = Set(names(chn))
    wanted = _expected_columns(model)
    renames = Dict{Symbol,Symbol}()
    for nm in wanted
        (nm in present || all(isascii, string(nm))) && continue
        damaged = Symbol(coltitle_restorer(_coltitle_serialize(string(nm))))
        damaged in present && !(damaged in wanted) && (renames[damaged] = nm)
    end
    return isempty(renames) ? chn : MCMCChains.replacenames(chn, renames)
end

# Every column a chain from `model` carries: free and derived variables alike.
_expected_columns(model::LogDensityModel) = Set{Symbol}(keys(flatten_named_tuple(
    model.arr2nt(collect(_draw_in_domain(Random.default_rng(), model.sample_priors, model.arr2nt))))))
_expected_columns(sys) = Set{Symbol}(list_parameter_names(sys))

# v1 files have two HDUs; the section table is HDU 3 when present.
function _read_sectionmap(fits, cols, colnames)
    sectionmap = Dict{Symbol,Vector{Symbol}}()
    length(fits) >= 3 || return sectionmap
    hdu = fits[3]
    sectbl = Table(hdu)
    (hasproperty(sectbl, :name) && hasproperty(sectbl, :section)) || return sectionmap
    known = Set(cols)
    for (nm, sec) in zip(sectbl.name, sectbl.section)
        key = get(colnames, strip(String(nm)), nothing)
        key in known || continue
        push!(get!(sectionmap, Symbol(strip(String(sec))), Symbol[]), key)
    end
    return sectionmap
end

# --- model ↔ chain agreement --------------------------------------------------

"""
    checkchain(model, chain; strict=true)

Assert that `chain` carries every free parameter `model` expects, and explain
the mismatch if it does not.

Worth doing explicitly because the failure it catches is quiet:
`mcmcchain2result` looks each parameter up by name and yields `missing` for
anything absent, so a chain from a *different* model — or from Octofitter v8,
whose planet-owned observations were named `<planet>_<obs>_<var>` — flows
through plotting and post-prediction producing nonsense rather than an error.

With `strict=false` the mismatch is a warning instead. Returns `chain`.
"""
function checkchain(model, chain::MCMCChains.Chains; strict::Bool=true)
    sys = hasproperty(model, :system) ? model.system : model
    present = Set(names(chain))
    missingnames = Symbol[]
    for nm in list_parameter_names(sys)
        # A vector-valued prior is flattened to `<name>_1`, `<name>_2`, … on
        # the way into a chain, so its base name is legitimately absent.
        (nm in present || Symbol(nm, "_1") in present) || push!(missingnames, nm)
    end
    isempty(missingnames) && return chain

    # If the chain has a column whose name *ends* with the one we wanted, it is
    # almost certainly a v1 file: `b_GPI_jitter` vs `GPI_jitter`.
    hints = String[]
    for nm in missingnames
        suffix = "_" * string(nm)
        for have in names(chain)
            if endswith(string(have), suffix)
                push!(hints, "$have  →  $nm")
                break
            end
        end
    end
    msg = "The chain does not match this model. Missing parameter(s): " *
          join(missingnames, ", ") * "."
    if !isempty(hints)
        msg *= "\n\nThe chain does have similarly-named columns:\n  " *
               join(hints, "\n  ") *
               "\n\nThat is v1's three-level `<planet>_<observation>_<variable>` naming. " *
               "v2 observations are not owned by a body, so they are named " *
               "`<observation>_<variable>`. Rename the columns, or re-run the fit."
    end
    strict ? error(msg) : @warn msg
    return chain
end

# Deliberately not exported, matching v1 and every documented call site: these
# are spelled `Octofitter.savechain(…)` / `Octofitter.loadchain(…)`, and
# `save`/`load` are names users' own scripts often own.
