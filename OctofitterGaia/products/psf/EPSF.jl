# Empirical image basis from DR4 epoch images of single stars.
#
# The windows of calibration stars (extract/extract_windows.py) are registered on the
# catalogue: a star's five-parameter solution puts it at (w*, z*) in each window's own
# local-plane coordinates to 0.1 mas along scan, so the samples of many stars, divided
# by the electrons the catalogue flux delivers in the exposure, trace the device's
# effective image at every sub-pixel phase. The table of an `ImageBasis` is fitted to
# them directly: the unknowns are the nodes, the model is the Catmull-Rom interpolant
# the likelihood will evaluate, so the interpolation error is part of the fit and not
# added to it.
#
#     y = b + a E [ Σ_n x^n (K_L ⋆ T_n)(Δw, Δz) ],   E = catalogue G flux × exposure
#
# with x the star's colour coordinate, a a flux scale per window (near one) and K_L the
# across-scan motion smear of the exposure: the image drifts across scan by
# L = (across-scan motion per TDI line) × (lines of the gate) while the charge is
# clocked along scan only, a boxcar of length L along z. T_n is the image of the device
# without that smear.
#
# Julia's HDF5 shows the extractor's arrays with their dimensions reversed:
# samples[ac + 1, al + 1, window].

module EPSF

using HDF5, LinearAlgebra, Statistics

const TDI_PERIOD = 982.8e-6                      # s per TDI line
const GATE_LINES = Dict(0 => 4500, 12 => 2900, 11 => 2048, 10 => 1024, 9 => 512, 8 => 256, 7 => 128, 6 => 64, 5 => 32, 4 => 16, 3 => 8, 2 => 4, 1 => 2)
const RAD2MAS = rad2deg(1.0) * 3_600_000
const NU_REF = 1.50                              # µm⁻¹, the colour the zeroth term is the image of
const NAL, NAC = 18, 12
const SATURATION = Ref(1.8e5)                  # e⁻: samples at or above are not used. Data/model is flat to 200 ke⁻ and falls 5–9 % above.

gate_lines(g) = get(GATE_LINES, Int(g) & 0xF, 0)

"The windows of calibration stars, one entry per window, and the stars' own columns."
struct Windows
    samples::Array{Float32,3}        # [ac, al, window], NaN beyond the window
    n_al::Vector{Int8}
    n_ac::Vector{Int8}
    star::Vector{Int32}              # index into the star columns (1-based)
    region::Vector{Int16}            # index into `regions`
    transit::Vector{Int64}
    fov::Vector{Int8}
    row::Vector{Int8}
    ccd::Vector{Int8}                # AF strip 1…9
    gate::Vector{Int8}               # gate number, 0 = none
    lines::Vector{Int32}             # TDI lines of the gate
    exposure::Vector{Float64}        # s
    w0::Vector{Float64}              # position of sample (0, 0), mas
    z0::Vector{Float64}
    dw::Vector{Float64}
    dz::Vector{Float64}
    cw::Vector{Float64}              # shear terms
    vz::Vector{Float64}
    wstar::Vector{Float64}           # the catalogue's star in the window's coordinates, mas
    zstar::Vector{Float64}
    smear::Vector{Float64}           # across-scan drift over the exposure, mas (signed)
    electrons::Vector{Float64}       # catalogue G flux × exposure
    background::Vector{Float64}      # e⁻ per sample
    background_err::Vector{Float64}
    nu::Vector{Float64}              # nu_eff_used_in_astrometry of the star
    gmag::Vector{Float64}
    year::Vector{Float64}            # Julian year TCB of the CCD crossing
    mu::Vector{Float64}              # across-scan pixel coordinate on the CCD
    ci::Vector{Float64}              # TDI lines since the last charge injection
    acq::Vector{Int32}               # ccd_acq_flags
    proc::Vector{Int32}              # ccd_proc_flags, first set
    centroid::Vector{Float64}        # DPAC's along-scan centroid, mas
    zcalc::Vector{Float64}           # DPAC's calculated across-scan position, mas
    af_flux::Vector{Float64}         # CCD photometry, e⁻/s
    regions::Vector{String}
    stars::Dict{String,Vector}       # per region concatenated star columns
end

Base.length(w::Windows) = length(w.star)

"""
    load_windows(files; keep = (cols) -> trues, columns of stars kept)

Read extractor files. Windows without geometry or epoch astrometry, with a gate that
is not single and clean, missing, at a CCD edge, with eliminated samples or a charge
injection inside are dropped here; `select(g)` may drop more, given the HDF5 `win`
group's column reader `g(name)` and the star reader `s(name)` (a vector of Bool per
window). With `agis = false` CCD transits that AGIS rejected stay in, if they are not from before its time
span: for a close pair it rejects a third of them, by scan angle.
"""
function load_windows(files; select=nothing, verbose=true, agis=true)
    parts = Windows[]
    for (ri, file) in enumerate(files)
        h5open(file, "r") do f
            haskey(f, "win") && haskey(f["win"], "star") || return
            g, s = f["win"], f["stars"]
            col(n) = read(g[n])
            scol(n) = read(s[n])
            star = col("star") .+ Int32(1)
            gate = col("gate")
            acq = col("ccd_acq_flags")
            w0 = Float64.(col("sample_pos_al"))
            # `used_by_agis_al` also removes the transits before AGIS's time span (September 2014), whose published
            # sample positions are wrong along scan by 4.7 pixels per CCD strip from AF5.
            ok = isfinite.(w0) .& isfinite.(col("sample_pos_ac")) .& (col("ea_found") .!= 0) .& (agis ? col("ea_used_by_agis_al") .!= 0 : 55197.0 .+ col("ea_obs_time_tcb") ./ 86400e9 .>= 56941.12) .& (gate .>= 0) .& (gate .< 16) .&
                 ((acq .& 0xB7) .== 0)
            select === nothing || (ok .&= select(col, scol, star))
            idx = findall(ok)
            isempty(idx) && return
            n = length(idx)
            # where the catalogue puts the star, in each window's coordinates
            ra, dec = deg2rad.(scol("ra")), deg2rad.(scol("dec"))
            plx, pmra, pmdec = scol("parallax"), scol("pmra"), scol("pmdec")
            ra0, dec0 = deg2rad.(col("ra0")[idx]), deg2rad.(col("dec0")[idx])
            tns = col("ea_obs_time_tcb")[idx]
            year = 2010.0 .+ tns ./ (86400e9 * 365.25)
            ψ = deg2rad.(col("scan_pos_angle")[idx])
            fal, fac = Float64.(col("parallax_factor_al")[idx]), Float64.(col("parallax_factor_ac")[idx])
            st = star[idx]
            wstar, zstar = zeros(n), zeros(n)
            for i in 1:n
                a, d = ra[st[i]], dec[st[i]]
                cosc = sin(dec0[i]) * sin(d) + cos(dec0[i]) * cos(d) * cos(a - ra0[i])
                ξ = cos(d) * sin(a - ra0[i]) / cosc * RAD2MAS + pmra[st[i]] * (year[i] - 2017.5)
                η = (cos(dec0[i]) * sin(d) - sin(dec0[i]) * cos(d) * cos(a - ra0[i])) / cosc * RAD2MAS + pmdec[st[i]] * (year[i] - 2017.5)
                wstar[i] = ξ * sin(ψ[i]) + η * cos(ψ[i]) + fal[i] * plx[st[i]]
                zstar[i] = -ξ * cos(ψ[i]) + η * sin(ψ[i]) + fac[i] * plx[st[i]]
            end
            gt = Int8.(gate[idx] .& 0xF)
            lines = Int32.(gate_lines.(gt))
            exposure = lines .* TDI_PERIOD
            n_ac = col("n_ac")[idx]
            ccd = col("ccd")[idx]
            pix = [n_ac[i] == 1 ? 12 : ccd[i] == 1 ? 2 : 1 for i in 1:n]
            vz = Float64.(col("shear_term_ac")[idx])
            samples = g["samples"][:, :, :][:, :, idx]
            stars = Dict{String,Vector}(k => scol(k) for k in keys(s))
            push!(parts, Windows(samples, col("n_al")[idx], n_ac, st, fill(Int16(ri), n), col("transit_id")[idx],
                col("fov")[idx], col("row")[idx], ccd, gt, lines, exposure, w0[idx], Float64.(col("sample_pos_ac")[idx]),
                Float64.(col("sample_size_al")[idx]), Float64.(col("sample_size_ac")[idx]), Float64.(col("shear_term_al")[idx]), vz,
                wstar, zstar, vz .* lines, scol("phot_g_mean_flux")[st] .* exposure,
                Float64.(col("background")[idx]) .* pix .* exposure, Float64.(col("background_err")[idx]) .* pix .* exposure,
                Float64.(scol("nu_eff_used_in_astrometry")[st]), Float64.(scol("phot_g_mean_mag")[st]), year,
                Float64.(col("ea_mu")[idx]), Float64.(col("ea_dist_to_last_ci")[idx]), acq[idx], col("ccd_proc_flags")[idx],
                col("ea_centroid_pos_al")[idx], col("ea_calculated_pos_ac")[idx], Float64.(col("ph_af_flux")[idx]),
                [basename(file)], stars))
            verbose && println(basename(file), ": ", n, " of ", length(ok), " windows"); flush(stdout)
        end
    end
    return _concat(parts)
end

function _concat(parts)
    length(parts) == 1 && return parts[1]
    # star indices become global
    off = cumsum([0; [length(p.stars["source_id"]) for p in parts[1:end-1]]])
    fields = fieldnames(Windows)
    vals = map(fields) do f
        if f == :samples
            cat((p.samples for p in parts)...; dims=3)
        elseif f == :star
            reduce(vcat, [p.star .+ Int32(o) for (p, o) in zip(parts, off)])
        elseif f == :region
            reduce(vcat, [fill(Int16(i), length(p)) for (i, p) in enumerate(parts)])
        elseif f == :regions
            reduce(vcat, [p.regions for p in parts])
        elseif f == :stars
            Dict{String,Vector}(k => reduce(vcat, [p.stars[k] for p in parts]) for k in keys(parts[1].stars))
        else
            reduce(vcat, [getfield(p, f) for p in parts])
        end
    end
    return Windows(vals...)
end

# ---------------------------------------------------
# The table and its interpolant
# ---------------------------------------------------

"Nodes of an image table: along scan x0 + (i-1) hx, across scan y0 + (j-1) hy [mas]."
struct Grid
    x0::Float64
    hx::Float64
    nx::Int
    y0::Float64
    hy::Float64
    ny::Int
end
Grid(; half_al=630.0, hx=15.0, half_ac=1485.0, hy=45.0) =
    Grid(-half_al, hx, 2 * round(Int, half_al / hx) + 1, -half_ac, hy, 2 * round(Int, half_ac / hy) + 1)
nnodes(g::Grid) = g.nx * g.ny

@inline function cubic_weights(t)
    t2 = t * t
    t3 = t2 * t
    return (-0.5t3 + t2 - 0.5t, 1.5t3 - 2.5t2 + 1, -1.5t3 + 2t2 + 0.5t, 0.5t3 - 0.5t2)
end

# Antiderivative from 0 of the Catmull-Rom cardinal kernel (support ±2, integral 1).
function _cr_integral(t)
    s, a = sign(t), abs(t)
    a >= 2 && return 0.5s
    a <= 1 && return s * (0.375a^4 - (2.5 / 3) * a^3 + a)
    F(u) = -0.125u^4 + (2.5 / 3) * u^3 - 2u^2 + 2u
    return s * (13 / 24 + F(a) - F(1.0))
end

"""
    smear_kernel(L, h) -> (offsets, weights)

The discrete kernel that turns the nodes of a Catmull-Rom table of step `h` into the
nodes of the table of its interpolant averaged over a boxcar of length `|L|`: node j of
the smeared table is Σ_m weights[m] T[j + offsets[m]].
"""
function smear_kernel(L, h)
    ℓ = abs(L) / h
    ℓ < 1e-6 && return [0], [1.0]
    M = ceil(Int, ℓ / 2 + 2)
    offs = collect(-M:M)
    w = [(_cr_integral(m + ℓ / 2) - _cr_integral(m - ℓ / 2)) / ℓ for m in offs]
    keep = findall(x -> abs(x) > 1e-14, w)
    return offs[keep], w[keep]
end

"The table `T[i, j]` smeared along its second axis by a boxcar of length `L`."
function smear_table(T::AbstractMatrix, L, h)
    offs, wk = smear_kernel(L, h)
    S = zeros(eltype(T), size(T))
    ny = size(T, 2)
    for (o, wt) in zip(offs, wk), j in 1:ny
        1 <= j + o <= ny || continue
        @views S[:, j] .+= wt .* T[:, j+o]
    end
    return S
end

"Bicubic value of table `T` at (x, y); zero when the stencil leaves the table."
@inline function interp(T::AbstractMatrix, g::Grid, x, y)
    ux, uy = (x - g.x0) / g.hx, (y - g.y0) / g.hy
    i, j = floor(Int, ux), floor(Int, uy)
    (i >= 1 && i <= g.nx - 3 && j >= 1 && j <= g.ny - 3) || return 0.0
    wx, wy = cubic_weights(ux - i), cubic_weights(uy - j)
    acc = 0.0
    @inbounds for q in 1:4, p in 1:4
        acc += wx[p] * wy[q] * T[i+p-1, j+q-1]      # as OctofitterGaia's ImageBasis: nodes i…i+3 (1-based)
    end
    return acc
end

# ---------------------------------------------------
# Masks and noise
# ---------------------------------------------------

"""
    sample_mask(win, k; saturation) -> BitMatrix [ac, al]

Samples of window `k` to use: inside the window, finite, and neither at or above
`saturation` electrons nor in the same across-scan column within two lines of one that
is (charge blooms along scan).
"""
function sample_mask(win::Windows, k; saturation=SATURATION[])
    S = @view win.samples[:, :, k]
    m = falses(NAC, NAL)
    na, nc = win.n_al[k], win.n_ac[k]
    @inbounds for i in 1:na, j in 1:nc
        m[j, i] = isfinite(S[j, i])
    end
    @inbounds for i in 1:na, j in 1:nc
        if isfinite(S[j, i]) && S[j, i] >= saturation
            for d in -2:2
                1 <= i + d <= na && (m[j, i+d] = false)
            end
        end
    end
    return m
end

# ---------------------------------------------------
# Least squares for the nodes
# ---------------------------------------------------

"""
    Fit(grid, nterms)

Normal equations for the nodes of `nterms` tables on `grid`.
"""
mutable struct Fit
    grid::Grid
    nterms::Int
    A::Matrix{Float64}               # lower triangle
    b::Vector{Float64}
    hits::Vector{Float64}            # weight that reached each node of the zeroth term
    nsamples::Int
end
Fit(grid::Grid, nterms::Int) = (n = nterms * nnodes(grid); Fit(grid, nterms, zeros(n, n), zeros(n), zeros(nnodes(grid)), 0))

"Colour coordinate of a star: its effective wavenumber from `NU_REF`, in units of 0.1 µm⁻¹."
colour(nu) = (nu - NU_REF) / 0.1

"""
    window_rows!(idx, val, grid, win, k, i, j, kern) -> n

The nodes (linear index into one term's table) and weights whose combination is the
smeared, interpolated table at sample (i, j) (zero-based) of window `k`. Returns the
number of entries, 0 when the sample's stencil is off the table.
"""
@inline function window_rows!(idx::Vector{Int}, val::Vector{Float64}, g::Grid, win::Windows, k, i, j, offs, wk)
    w = win.w0[k] + i * win.dw[k] + j * win.cw[k] - win.wstar[k]
    z = win.z0[k] + j * win.dz[k] + i * win.vz[k] - win.zstar[k]
    ux, uy = (w - g.x0) / g.hx, (z - g.y0) / g.hy
    ix, jy = floor(Int, ux), floor(Int, uy)
    (ix >= 1 && ix <= g.nx - 3 && jy >= 1 && jy <= g.ny - 3) || return 0
    wx, wy = cubic_weights(ux - ix), cubic_weights(uy - jy)
    # across-scan weights after the smear: combine the four interpolation weights with the kernel
    jlo = jy + first(offs)
    nj = 4 + last(offs) - first(offs)
    n = 0
    @inbounds for c in 1:nj
        jj = jlo + c - 1
        (1 <= jj <= g.ny) || continue
        acc = 0.0
        for q in 1:4
            m = c - q + first(offs)             # kernel offset that brings node jj to stencil node q
            mi = m - first(offs) + 1
            (1 <= mi <= length(wk) && offs[mi] == m) && (acc += wy[q] * wk[mi])
        end
        acc == 0.0 && continue
        for p in 1:4
            n += 1
            idx[n] = (jj - 1) * g.nx + ix + p - 1
            val[n] = wx[p] * acc
        end
    end
    return n
end

"Read noise per sample [e⁻] and the fractional error of the image model assumed when weighting."
Base.@kwdef struct Noise
    read::Float64 = 5.0
    model::Float64 = 0.02
end

"""
    accumulate!(fit, win, ks, amp; tables = nothing, noise, saturation)

Add the windows `ks` to the normal equations. `amp[k]` is the flux scale of window k
(times `win.electrons[k]`). The weights come from `tables` (the current fit) when
given, from the data otherwise.
"""
function accumulate!(fit::Fit, win::Windows, ks, amp; tables=nothing, noise=Noise(), saturation=SATURATION[], clip=Inf)
    g, NT = fit.grid, fit.nterms
    nn = nnodes(g)
    idx, val = zeros(Int, 4096), zeros(4096)
    row_i, row_v = zeros(Int, 4096 * NT), zeros(4096 * NT)
    for k in ks
        offs, wk = smear_kernel(win.smear[k], g.hy)
        x = colour(win.nu[k])
        E = amp[k] * win.electrons[k]
        E > 0 || continue
        mask = sample_mask(win, k; saturation)
        Ts = tables === nothing ? nothing : [smear_table(tables[n], win.smear[k], g.hy) for n in 1:NT]
        for i in 0:win.n_al[k]-1, j in 0:win.n_ac[k]-1
            mask[j+1, i+1] || continue
            n = window_rows!(idx, val, g, win, k, i, j, offs, wk)
            n == 0 && continue
            y = win.samples[j+1, i+1, k] - win.background[k]
            μ = y
            if Ts !== nothing
                w = win.w0[k] + i * win.dw[k] + j * win.cw[k] - win.wstar[k]
                z = win.z0[k] + j * win.dz[k] + i * win.vz[k] - win.zstar[k]
                μ = 0.0
                xp = 1.0
                for t in 1:NT
                    μ += xp * interp(Ts[t], g, w, z)
                    xp *= x
                end
                μ *= E
            end
            var = max(μ, 0.0) + win.background[k] + noise.read^2 + (noise.model * μ)^2
            abs(y - μ) > clip * sqrt(var) && continue
            wt = E^2 / var
            target = y / E
            # the row over all terms
            m = 0
            xp = 1.0
            for t in 1:NT
                for c in 1:n
                    m += 1
                    row_i[m] = (t - 1) * nn + idx[c]
                    row_v[m] = xp * val[c]
                end
                xp *= x
            end
            @inbounds for c in 1:n
                fit.hits[idx[c]] += wt * abs(val[c])
            end
            @inbounds for a in 1:m
                ia, va = row_i[a], row_v[a] * wt
                fit.b[ia] += va * target
                for b2 in 1:m
                    ib = row_i[b2]
                    ib <= ia && (fit.A[ia, ib] += va * row_v[b2])
                end
            end
            fit.nsamples += 1
        end
    end
    return fit
end

"""
    solve(fit; ridge, smooth) -> Vector of tables [nx, ny]

Nodes with no data are held at zero by a ridge; a second-difference penalty ties
sparse nodes to their neighbours. Both are relative to the weakest twentieth of the
nodes that have data.
"""
function solve(fit::Fit; ridge=1e-6, smooth=1e-4)
    g, NT = fit.grid, fit.nterms
    nn = nnodes(g)
    A = copy(fit.A)
    for t in 1:NT
        o = (t - 1) * nn
        # The information per node spans orders of magnitude (the wings' samples have small variance, the core's
        # carry the model error), so the penalties are set against the weakest nodes that have data at all.
        d = sort!([A[o+i, o+i] for i in 1:nn if A[o+i, o+i] > 0])
        isempty(d) && error("term $t has no data")
        st = d[max(1, length(d) ÷ 20)]
        for i in 1:nn
            A[o+i, o+i] += ridge * st + 1e-11 * d[end]      # the second keeps the factorisation above rounding
        end
        λ = smooth * st
        # second differences along each axis
        for j in 1:g.ny, i in 2:g.nx-1
            c = o + (j - 1) * g.nx + i
            _add_penalty!(A, (c - 1, c, c + 1), (1.0, -2.0, 1.0), λ)
        end
        for j in 2:g.ny-1, i in 1:g.nx
            c = o + (j - 1) * g.nx + i
            _add_penalty!(A, (c - g.nx, c, c + g.nx), (1.0, -2.0, 1.0), λ)
        end
    end
    F = cholesky!(Symmetric(A, :L))
    θ = F \ fit.b
    return [reshape(θ[(t-1)*nn+1:t*nn], g.nx, g.ny) for t in 1:NT]
end

@inline function _add_penalty!(A, ids, cs, λ)
    for a in 1:3, b in 1:3
        ids[b] <= ids[a] && (A[ids[a], ids[b]] += λ * cs[a] * cs[b])
    end
end

# ---------------------------------------------------
# A window against the tables
# ---------------------------------------------------

"""
    window_model(tables, grid, win, k; dw = 0, dz = 0) -> (model [ac, al], dmodel/dw, dmodel/dz)

Fraction of the catalogue electrons in each sample of window `k`, for the star displaced
by (`dw`, `dz`) mas from the catalogue, and its derivatives with respect to the
displacement (finite differences of the interpolant).
"""
function window_model(tables, g::Grid, win::Windows, k; dw=0.0, dz=0.0, δ=(0.5, 1.5))
    NT = length(tables)
    x = colour(win.nu[k])
    T = zeros(g.nx, g.ny)
    xp = 1.0
    for t in 1:NT
        T .+= xp .* tables[t]
        xp *= x
    end
    Ts = smear_table(T, win.smear[k], g.hy)
    M, Mw, Mz = zeros(NAC, NAL), zeros(NAC, NAL), zeros(NAC, NAL)
    for i in 0:win.n_al[k]-1, j in 0:win.n_ac[k]-1
        w = win.w0[k] + i * win.dw[k] + j * win.cw[k] - win.wstar[k] - dw
        z = win.z0[k] + j * win.dz[k] + i * win.vz[k] - win.zstar[k] - dz
        M[j+1, i+1] = interp(Ts, g, w, z)
        Mw[j+1, i+1] = (interp(Ts, g, w - δ[1], z) - interp(Ts, g, w + δ[1], z)) / (2δ[1])
        Mz[j+1, i+1] = (interp(Ts, g, w, z - δ[2]) - interp(Ts, g, w, z + δ[2])) / (2δ[2])
    end
    return M, Mw, Mz
end

"""
    fit_window(tables, grid, win, k; shift = false, noise, saturation)
        -> (; amp, dw, dz, bg, chi2, n, resid)

Flux scale of window `k` against the tables (and, with `shift`, the star's displacement
from the catalogue position and a background offset [e⁻ per sample]), by weighted least
squares; `resid` is (data − model)/σ per sample, NaN where masked.
"""
function fit_window(tables, g::Grid, win::Windows, k; shift=false, background=false, noise=Noise(), saturation=SATURATION[], iterations=3)
    mask = sample_mask(win, k; saturation)
    E = win.electrons[k]
    amp, dw, dz, bg = 1.0, 0.0, 0.0, 0.0
    resid = fill(NaN, NAC, NAL)
    chi2, nused = NaN, 0
    np = 1 + (shift ? 2 : 0) + (background ? 1 : 0)
    for it in 1:iterations
        M, Mw, Mz = window_model(tables, g, win, k; dw, dz)
        H = zeros(np, np)
        r = zeros(np)
        col = zeros(np)
        chi2, nused = 0.0, 0
        for i in 1:win.n_al[k], j in 1:win.n_ac[k]
            mask[j, i] || continue
            μ = amp * E * M[j, i]
            var = max(μ, 0.0) + win.background[k] + noise.read^2 + (noise.model * μ)^2
            y = win.samples[j, i, k] - win.background[k] - bg
            col[1] = E * M[j, i]
            c = 1
            if shift
                col[2] = amp * E * Mw[j, i]
                col[3] = amp * E * Mz[j, i]
                c = 3
            end
            background && (col[c+1] = 1.0)
            d = y - μ
            resid[j, i] = d / sqrt(var)
            chi2 += d^2 / var
            nused += 1
            for a in 1:np
                r[a] += col[a] * d / var
                for b in 1:np
                    H[a, b] += col[a] * col[b] / var
                end
            end
        end
        nused > np + 2 || break
        Δ = try
            Symmetric(H) \ r
        catch
            break
        end
        amp += Δ[1]
        if shift
            dw += clamp(Δ[2], -30, 30)
            dz += clamp(Δ[3], -90, 90)
        end
        background && (bg += Δ[shift ? 4 : 2])
    end
    return (; amp, dw, dz, bg, chi2, n=nused, resid)
end

# ---------------------------------------------------
# Shape modes: what a static table per device leaves, as a low-rank model
# ---------------------------------------------------
#
# The residual of window k, as a fraction of its catalogue electrons, is modelled as
#
#     ρ_k(Δw, Δz) = Σ_m c[g(k), m] (K_L ⋆ S_m^{d(k)})(Δw, Δz)
#
# with S_m^d the m-th shape mode of device d (a table on a coarser grid) and c the
# coefficients of group g: a window, or a field-of-view transit whose windows then share
# them. Tables and coefficients are found by alternating least squares, and rotated at
# the end so that the coefficients are uncorrelated with unit variance and the modes are
# ordered by the variance they carry: a coefficient of one is one standard deviation of
# what the calibration stars show.

"""
    residuals(tables_of, grid, win, ks, amp; noise) -> (ρ, wt)

Per sample of the windows `ks`: the data minus the background and the device's model
at flux scale `amp[k]`, divided by the catalogue electrons, and its weight (inverse
variance in the same units; zero where the sample is not used). `tables_of(k)` gives
window k's device tables. Arrays are [ac, al, index in ks].
"""
function residuals(tables_of, g::Grid, win::Windows, ks, amp; noise=Noise(), clip=8.0)
    ρ = zeros(Float32, NAC, NAL, length(ks))
    wt = zeros(Float32, NAC, NAL, length(ks))
    Threads.@threads for q in eachindex(ks)
        k = ks[q]
        M, _, _ = window_model(tables_of(k), g, win, k)
        mask = sample_mask(win, k)
        E = win.electrons[k]
        for i in 1:win.n_al[k], j in 1:win.n_ac[k]
            mask[j, i] || continue
            μ = amp[k] * E * M[j, i]
            var = max(μ, 0.0) + win.background[k] + noise.read^2 + (noise.model * μ)^2
            d = win.samples[j, i, k] - win.background[k] - μ
            abs(d) > clip * sqrt(var) && continue
            ρ[j, i, q] = d / E
            wt[j, i, q] = E^2 / var
        end
    end
    return ρ, wt
end

"""
    fit_modes(grid, win, ks, dev, grp, ρ, wt, M; iterations, ridge, init) -> (S, c, history)

`M` shape modes for the windows `ks`: `dev[q]` (1…D) is the device of the q-th window,
`grp[q]` (1…G) its coefficient group. Returns `S[d][m]`, tables on `grid`; `c[g, m]`;
and the weighted sum of squared residuals per sample after each iteration.
"""
function fit_modes(g::Grid, win::Windows, ks, dev, grp, ρ, wt, M; iterations=8, ridge=1.0, smooth=1e-3, init=nothing, verbose=true,
    ndev=maximum(dev))
    D, G = max(ndev, maximum(dev)), maximum(grp)
    nn = nnodes(g)
    c = init === nothing ? randn(G, M) : copy(init)
    S = [[zeros(g.nx, g.ny) for _ in 1:M] for _ in 1:D]
    by_dev = [findall(==(d), dev) for d in 1:D]
    by_grp = [Int[] for _ in 1:G]
    for (q, gi) in enumerate(grp)
        push!(by_grp[gi], q)
    end
    history = Float64[]
    nsamp = count(>(0), wt)
    for it in 1:iterations
        # tables given coefficients, device by device
        Threads.@threads for d in 1:D
            A, b = zeros(M * nn, M * nn), zeros(M * nn)
            idx, val = zeros(Int, 4096), zeros(4096)
            ri, rv = zeros(Int, 4096 * M), zeros(4096 * M)
            for q in by_dev[d]
                k = ks[q]
                offs, wk = smear_kernel(win.smear[k], g.hy)
                for i in 0:win.n_al[k]-1, j in 0:win.n_ac[k]-1
                    w = wt[j+1, i+1, q]
                    w > 0 || continue
                    n = window_rows!(idx, val, g, win, k, i, j, offs, wk)
                    n == 0 && continue
                    m = 0
                    for t in 1:M, a in 1:n
                        m += 1
                        ri[m] = (t - 1) * nn + idx[a]
                        rv[m] = c[grp[q], t] * val[a]
                    end
                    y = ρ[j+1, i+1, q]
                    @inbounds for a in 1:m
                        ia, va = ri[a], rv[a] * w
                        b[ia] += va * y
                        for b2 in 1:m
                            ib = ri[b2]
                            ib <= ia && (A[ia, ib] += va * rv[b2])
                        end
                    end
                end
            end
            for t in 1:M
                o = (t - 1) * nn
                dd = sort!([A[o+i, o+i] for i in 1:nn if A[o+i, o+i] > 0])
                isempty(dd) && (dd = [1.0])                  # a device without windows among the sampled transits: zero modes
                st = dd[max(1, length(dd) ÷ 2)]
                for i in 1:nn
                    A[o+i, o+i] += 1e-3 * st + 1e-11 * dd[end]
                end
                λ = smooth * st
                for j in 1:g.ny, i in 2:g.nx-1
                    cc = o + (j - 1) * g.nx + i
                    _add_penalty!(A, (cc - 1, cc, cc + 1), (1.0, -2.0, 1.0), λ)
                end
                for j in 2:g.ny-1, i in 1:g.nx
                    cc = o + (j - 1) * g.nx + i
                    _add_penalty!(A, (cc - g.nx, cc, cc + g.nx), (1.0, -2.0, 1.0), λ)
                end
            end
            θ = cholesky!(Symmetric(A, :L)) \ b
            for t in 1:M
                S[d][t] .= reshape(view(θ, (t-1)*nn+1:t*nn), g.nx, g.ny)
            end
        end
        # coefficients given tables, group by group
        sse = zeros(Threads.maxthreadid())
        Threads.@threads for gi in 1:G
            H, r = zeros(M, M), zeros(M)
            u = zeros(M)
            rows = Tuple{Float64,Float64,NTuple{8,Float64}}[]          # (y, w, mode values) for the residual sum
            for q in by_grp[gi]
                k = ks[q]
                Ts = [smear_table(S[dev[q]][t], win.smear[k], g.hy) for t in 1:M]
                for i in 0:win.n_al[k]-1, j in 0:win.n_ac[k]-1
                    w = wt[j+1, i+1, q]
                    w > 0 || continue
                    x = win.w0[k] + i * win.dw[k] + j * win.cw[k] - win.wstar[k]
                    z = win.z0[k] + j * win.dz[k] + i * win.vz[k] - win.zstar[k]
                    for t in 1:M
                        u[t] = interp(Ts[t], g, x, z)
                    end
                    y = ρ[j+1, i+1, q]
                    for a in 1:M
                        r[a] += w * u[a] * y
                        for b2 in 1:M
                            H[a, b2] += w * u[a] * u[b2]
                        end
                    end
                    push!(rows, (y, w, ntuple(t -> t <= M ? u[t] : 0.0, 8)))
                end
            end
            for a in 1:M
                H[a, a] += ridge * 1e-12 * max(tr(H), 1e-300) + 1e-300
            end
            cg = Symmetric(H) \ r
            c[gi, :] .= cg
            acc = 0.0
            for (y, w, uu) in rows
                acc += w * (y - sum(cg[t] * uu[t] for t in 1:M))^2
            end
            sse[Threads.threadid()] += acc
        end
        push!(history, sum(sse) / nsamp)
        verbose && (println("  modes iteration $it: weighted residual² per sample ", round(history[end]; digits=3)); flush(stdout))
    end
    # rotate: unit-variance, uncorrelated coefficients, modes by decreasing variance carried
    μc = mean(c; dims=1)
    F = svd(c ./ sqrt(G))                      # c = sqrt(G) U Σ Vᵀ: second moment about zero, so a mean shape stays a mode
    R = F.V * Diagonal(F.S)                    # S_new = S R, c_new = sqrt(G) U
    cnew = F.U .* sqrt(G)
    Snew = [[sum(R[t, m] * S[d][t] for t in 1:M) for m in 1:M] for d in 1:D]
    return Snew, cnew, history
end

end # module
