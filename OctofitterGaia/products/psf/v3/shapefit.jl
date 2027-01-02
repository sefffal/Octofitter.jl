# The shape part of a star's epoch images, compressed once per transit.
#   data  = samples of all windows of a transit, background taken off
#   scene = N_A P(x_A) + N_B P(x_A + D),  P = library v3 (static table + colour + expected shape), smeared across scan
#   covariance S = photon + read noise + floors at a reference scene, plus the marginalised directions (per window: background, flux, shifts, a little shape;
#                  per transit: flux, across-scan shift, the 16 shape modes). S is then held fixed, so ln L is quadratic in the fluxes.
# The star's own along-scan place x_A is a free number of every transit (profiled, with its Laplace term): the pixels then say nothing about the star's
# position, which is DPAC's centroid's job, and only the image's shape is used.
include(joinpath(@__DIR__, "..", "EPSF.jl")); using .EPSF; include("wide.jl"); include("wings.jl"); include("modes3.jl")
function shape_terms(year, mu, nu, G; NT=48, T0=2014.75, T1=2020.1)
    m = (mu - 1000) / 1000; x = EPSF.colour(nu); g = (clamp(G, 5.0, 15.0) - 11) / 2
    t = clamp((year - T0) / (T1 - T0), 0, 1) * (NT - 1); i = clamp(floor(Int, t), 0, NT - 2); tv = zeros(NT); tv[i+1] = 1 - (t - i); tv[i+2] = t - i
    return [tv; tv .* m; tv .* ((3m^2 - 1) / 2); (5m^3 - 3m) / 2; x; x^2; x * m; g; g^2]
end
const SG = EPSF.Grid(; half_al=600.0, hx=15.0, half_ac=1260.0, hy=45.0)         # the modes on the spacing of FG: nodes of FG, a smaller extent
const SI = round(Int, (SG.x0 - FG.x0) / FG.hx); const SJ = round(Int, (SG.y0 - FG.y0) / FG.hy)
const PIXAL = 58.933
"""
Light conservation. The tables and modes were fitted with a free flux per window, so either may carry a factor that depends on the star's sub-pixel phase:
all samples of a window share it. A star's light summed over the samples does not depend on the phase, and a change of shape adds none. `phase_sum` is the sum of a table
over the sample grid at each node's phase; `level` gives the table the same sum at every phase, and `conserve` takes T * e(phase) off a mode so that its sum is zero.
"""
function phase_sum(A, g, pz; rw=540.0, rz=1061.0)
    nw, nz = 16, 16; S = zeros(nw + 1, nz + 1)
    for j in 1:nz, i in 1:nw; w0 = (i - 1) / nw * PIXAL; z0 = (j - 1) / nz * pz; S[i, j] = sum(EPSF.interp(A, g, w0 + PIXAL * m, z0 + pz * n) for m in -10:9, n in -ceil(Int, rz / pz):ceil(Int, rz / pz)-1 if abs(w0 + PIXAL * m) <= rw && abs(z0 + pz * n) <= rz; init=0.0); end
    S[nw+1, :] = S[1, :]; S[:, nz+1] = S[:, 1]; return S
end
function at_phase(S, w, z, pz); u = mod(w, PIXAL) / PIXAL * 16; v = mod(z, pz) / pz * 16; i = min(floor(Int, u), 15); j = min(floor(Int, v), 15); a = u - i; b = v - j; (1 - a) * (1 - b) * S[i+1, j+1] + a * (1 - b) * S[i+2, j+1] + (1 - a) * b * S[i+1, j+2] + a * b * S[i+2, j+2]; end
function level!(A, B, g, pz)
    S = phase_sum(A, g, pz); m = mean(view(S, 1:16, 1:16))
    for j in 1:g.ny, i in 1:g.nx; w = g.x0 + (i - 1) * g.hx; z = g.y0 + (j - 1) * g.hy; u = 1 - wide_weight(w, z); u > 0 || continue; q = 1 + u * (m / at_phase(S, w, z, pz) - 1); A[i, j] *= q; B[i, j] *= q; end
end
conserve(M, gm, T, gt, pz) = (E = phase_sum(M, gm, pz) ./ phase_sum(T, gt, pz); [M[i, j] - (w = gm.x0 + (i - 1) * gm.hx; z = gm.y0 + (j - 1) * gm.hy; EPSF.interp(T, gt, w, z) * at_phase(E, w, z, pz)) for i in 1:gm.nx, j in 1:gm.ny])
"""
Band limit. A 1.45 x 0.50 m aperture passes nothing finer than lambda / D: periods of 57 mas along scan and 165 mas across, at 400 nm. Nodes of 15 x 45 mas can carry
finer structure, which in a fitted table is noise (held-out evidence rises up to a limit of 75 x 220 mas, and falls steeply at 90 or 270); and a noisy image is always fitted better by a slightly blurred copy of itself, that is, by a false close pair.
Convolution with a windowed sinc (half width of `lobes` zero crossings), renormalised, with edges repeated.
"""
function bandlimit(A, hw, hz; pw=75.0, pz=220.0, lobes=6)
    ker(h, P) = (n = ceil(Int, lobes * P / 2 / h); k = [sinc(2 * i * h / P) * cospi(i / (2n + 2))^2 for i in -n:n]; k ./ sum(k)); nx, ny = size(A); B = zeros(nx, ny); C = zeros(nx, ny)
    pw > 0 ? (k = ker(hw, pw); n = length(k) ÷ 2; for j in 1:ny, m in -n:n, i in 1:nx; B[i, j] += k[m+n+1] * A[clamp(i + m, 1, nx), j]; end) : (B .= A)
    pz > 0 ? (k = ker(hz, pz); n = length(k) ÷ 2; for j in 1:ny, m in -n:n, i in 1:nx; C[i, j] += k[m+n+1] * B[i, clamp(j + m, 1, ny)]; end) : (C .= B)
    return C
end
struct Lib3
    T::Dict{String,NTuple{2,Matrix{Float32}}}                      # device => image at NU_REF, change per 0.1 um^-1
    S::Dict{NTuple{4,Int},Vector{Matrix{Float32}}}                 # (fov, row, strip, 1-D) => modes on SG
    B::Dict{NTuple{2,Int},Matrix{Float64}}
end
"Library v3 from its parts. `modes = false` leaves the shape out (static tables only)."
function Lib3(; dir="$LIBDIR/v3", core="$LIBDIR/v2", rows=[(f, r) for f in 1:2 for r in 1:7], modes=true, oned=true, phase=true, band=(75.0, 220.0))
    L = Lib3(Dict(), Dict(), Dict()); lk = ReentrantLock()
    for (f, r) in rows
        two = spliced_library(f, r; core, wide=dir); M = modes ? h5open(h -> (B = read(h["B"]); S = Dict(k => read(h[k*"/S"]) for k in keys(h) if k != "B"); (; B, S)), "$dir/modes_fov$(f)_row$(r).h5") : nothing
        modes && (L.B[(f, r)] = M.B)
        Threads.@threads for s in 1:9
            n0 = "fov$(f)_row$(r)_af$(s)_g0"; haskey(two, n0) || continue
            band !== nothing && for k in keys(two); occursin("_af$(s)_", k) && (two[k] = [bandlimit(x, FG.hx, FG.hy; pw=band[1], pz=band[2]) for x in two[k]]); end
            pz = s == 1 ? 2PIXAC : PIXAC; phase && for k in keys(two); occursin("_af$(s)_", k) && level!(two[k][1], two[k][2], FG, pz); end
            for (k, v) in two; occursin("_af$(s)_", k) && lock(() -> L.T[k] = (Float32.(v[1]), Float32.(v[2])), lk); end
            # one-dimensional windows: the ungated 2-D image summed over the twelve pixels
            np = s == 1 ? 6 : 12; st = s == 1 ? 2PIXAC : PIXAC; off = [(p - (np - 1) / 2) * st for p in 0:np-1]
            function sm(A, g); Y = [sum(EPSF.interp(A, g, g.x0 + (i - 1) * g.hx, g.y0 + (j - 1) * g.hy + o) for o in off) for i in 1:g.nx, j in 1:g.ny]; band === nothing && return Y
                n_ = round(Int, st / 2 / g.hy); w_ = [abs(m) * g.hy <= st / 2 ? 1.0 : 0.0 for m in -n_:n_]; w_ ./= sum(w_); [sum(w_[m+n_+1] * Y[i, clamp(j + m, 1, g.ny)] for m in -n_:n_) for i in 1:g.nx, j in 1:g.ny]; end      # averaged over one pixel of it
            a, b = sm(two[n0][1], FG), sm(two[n0][2], FG)
            if oned; x = h5read("$dir/oned_fov$(f)_row$(r).h5", "af$s"); a .+= x; end           # the 1-D windows' own correction, on top of the expected shape (build_1d.jl)
            lock(() -> L.T[n0*"_1d"] = (Float32.(a), Float32.(b)), lk)
            modes || continue
            S = M.S["af$s"]; S2 = [[EPSF.interp(view(S, m, :, :), MG, SG.x0 + (i - 1) * SG.hx, SG.y0 + (j - 1) * SG.hy) for i in 1:SG.nx, j in 1:SG.ny] for m in axes(S, 1)]; band !== nothing && (S2 = [bandlimit(m, SG.hx, SG.hy; pw=band[1], pz=band[2]) for m in S2]); phase && (S2 = [conserve(m, SG, two[n0][1], FG, pz) for m in S2])
            lock(() -> (L.S[(f, r, s, 0)] = [Float32.(x) for x in S2]; L.S[(f, r, s, 1)] = [Float32.(sm(x, SG)) for x in S2]), lk)
        end
    end
    return L
end
nmodes(L::Lib3) = isempty(L.S) ? 0 : length(first(values(L.S)))

# widths: marginal likelihood of held-out single stars (calib_noise.jl)
Base.@kwdef struct NoiseModel
    frac::Float64 = 0.013           # error of a sample, fraction of its own light
    floor::Float64 = 1.3e-5         # and of the star's whole light
    wflux::Float64 = 0.008; tflux::Float64 = 0.04
    wshift::NTuple{2,Float64} = (0.3, 1.5); tshift::Float64 = 60.0      # across scan, in effect free; the along-scan place is free exactly
    wshape::Float64 = 0.45; nw::Int = 16                                # each window's own shape: this fraction of the first nw modes
    tshape::Float64 = 1.0
    patch::Float64 = 0.02; pw::Float64 = 40.0; pz::Float64 = 120.0      # smooth error beyond the modes, shared by the strips: fraction of the local light, in Gaussian patches of this size [mas]
    tal::Float64 = 0.0              # along-scan shift of a transit inside S; zero because `profile` frees it, used only when calibrating these widths
end
"One transit's samples and, per window, the star's smeared tables."
struct Pix
    ks::Vector{Int}; n::Int; rng::Vector{UnitRange{Int}}
    w::Vector{Float64}; z::Vector{Float64}; y::Vector{Float64}; bg::Vector{Float64}; E::Vector{Float64}; bgs::Vector{Float64}    # offsets from the catalogue star, data, background, star electrons
    tab::Vector{Matrix{Float32}}; modes::Vector{Vector{Matrix{Float32}}}; psi::Float64
end
"Tables of window k for a source of effective wavenumber nu, with the transit's expected shape."
function window_tables(L, win, k, nu, cbar)
    d = device(win, k); T1, T2 = L.T[d]; T = T1 .+ Float32(EPSF.colour(nu)) .* T2; oned = win.n_ac[k] == 1; L_ = oned ? 0.0 : win.smear[k]; S = Matrix{Float32}[]
    if !isempty(L.S)
        S0 = L.S[(win.fov[k], win.row[k], win.ccd[k], Int(oned))]
        for m in eachindex(S0); @views T[SI+1:SI+SG.nx, SJ+1:SJ+SG.ny] .+= Float32(cbar[m]) .* S0[m]; end
        S = [Float32.(EPSF.smear_table(s, L_, SG.hy)) for s in S0]
    end
    return Float32.(EPSF.smear_table(T, L_, FG.hy)), S
end
has(L, win, k) = haskey(L.T, device(win, k)) && (win.n_ac[k] == 1 ? win.gate[k] == 0 : true)
function Pix(L, win, ks, psi; mask=true)
    ks = [k for k in ks if has(L, win, k) && isfinite(win.background[k]) && count(EPSF.sample_mask(win, k)) > 12]; w = Float64[]; z = Float64[]; y = Float64[]; bg = Float64[]; E = Float64[]; rng = UnitRange{Int}[]; tab = Matrix{Float32}[]; mo = Vector{Matrix{Float32}}[]; bgs = Float64[]
    for k in ks
        m = EPSF.sample_mask(win, k); a = length(w)
        for i in 1:win.n_al[k], j in 1:win.n_ac[k]
            m[j, i] || continue
            push!(w, win.w0[k] + (i - 1) * win.dw[k] + (j - 1) * win.cw[k] - win.wstar[k]); push!(z, win.z0[k] + (j - 1) * win.dz[k] + (i - 1) * win.vz[k] - win.zstar[k]); push!(y, win.samples[j, i, k] - win.background[k]); push!(bg, win.background[k]); push!(E, win.electrons[k])
        end
        push!(rng, a+1:length(w)); cb = isempty(L.S) ? Float64[] : vec(shape_terms(win.year[k], win.mu[k], win.nu[k], win.gmag[k])' * L.B[(win.fov[k], win.row[k])])
        t, s = window_tables(L, win, k, win.nu[k], cb); push!(tab, t); push!(mo, s); push!(bgs, isfinite(win.background_err[k]) ? max(win.background_err[k], 1.0) : max(0.2abs(win.background[k]), 1.0))
    end
    p = Pix(ks, length(w), rng, w, z, y, bg, E, bgs, tab, mo, psi)
    return mask ? subset(p, one_strip_light(p; db=all(k -> win.n_ac[k] == 1, ks) ? 600.0 : 200.0)) : p       # one-dimensional windows sum 2.1 arcsec across scan, so the star's drift between strips hardly matters
end
"""
Samples with light that no other strip of the transit has near the same place: cosmic rays and glitches. A companion, or any error of the PSF library,
is in every strip, so the choice does not depend on the scene. Compared are residuals from the single star in units of its light; a sample is left out with its neighbours.
"""
function one_strip_light(p::Pix; nsig=6.0, slack=1.5, da=65.0, db=200.0, tol=0.06)     # tol: how much strips may differ where the star itself is bright
    mu = p.E .* image(p, 0.0, 0.0); x = (p.y .- mu) ./ p.E; sg = sqrt.(max.(mu, 0) .+ p.bg .+ 25 .+ (tol .* mu) .^ 2 .+ (5e-5 .* p.E) .^ 2) ./ p.E; bad = falses(p.n); length(p.rng) < 4 && return bad
    hi = Float64[]; lo = Float64[]
    for (q, r) in enumerate(p.rng), s in r
        abs(x[s]) > nsig * sg[s] || continue
        empty!(hi); empty!(lo)
        for (q2, r2) in enumerate(p.rng)
            q2 == q && continue; a = -Inf; b = Inf
            for t in r2; (abs(p.w[t] - p.w[s]) < da && abs(p.z[t] - p.z[s]) < db) || continue; a = max(a, x[t]); b = min(b, x[t]); end
            isfinite(a) && (push!(hi, a); push!(lo, b))
        end
        length(hi) < 3 && continue
        bad[s] = x[s] > max(slack * median(hi), 0) + nsig * sg[s] || x[s] < min(slack * median(lo), 0) - nsig * sg[s]
    end
    out = copy(bad); for r in p.rng, s in r; bad[s] || continue; for t in r; abs(p.w[t] - p.w[s]) < 70 && abs(p.z[t] - p.z[s]) < 190 && (out[t] = true); end; end
    return out
end
"The transit without the samples in `bad`; a window that loses more than a third goes entirely."
function subset(p::Pix, bad)
    any(bad) || return p
    Q = [q for q in eachindex(p.rng) if count(view(bad, p.rng[q])) <= length(p.rng[q]) / 3]; idx = Int[]; rng = UnitRange{Int}[]
    for q in Q; a = length(idx); append!(idx, [s for s in p.rng[q] if !bad[s]]); push!(rng, a+1:length(idx)); end
    return Pix(p.ks[Q], length(idx), rng, p.w[idx], p.z[idx], p.y[idx], p.bg[idx], p.E[idx], p.bgs[Q], p.tab[Q], p.modes[Q], p.psi)
end

"Fraction of light in every sample for a source at (a, b) from the catalogue star."
function image!(out, p::Pix, a, b)
    for (q, r) in enumerate(p.rng); T = p.tab[q]; @inbounds for s in r; out[s] = EPSF.interp(T, FG, p.w[s] - a, p.z[s] - b); end; end
    return out
end
image(p, a, b) = image!(zeros(p.n), p, a, b)
"Images at the along-scan offsets `as` for one across-scan offset b, [sample, offset], times each sample's factor c; into `out`."
function images!(out::AbstractMatrix{F}, p::Pix, as, b, c) where {F}
    na = length(as); fill!(out, zero(F)); line = zeros(F, FG.nx); row = zeros(F, na); ao = F.(as ./ FG.hx)
    for (q, r) in enumerate(p.rng)
        T = p.tab[q]
        for s in r
            u = (p.z[s] - b - FG.y0) / FG.hy; j = floor(Int, u); 1 <= j <= FG.ny - 3 || continue; v = F.(EPSF.cubic_weights(u - j)) .* F(c[s])
            @inbounds @simd for i in 1:FG.nx; line[i] = v[1] * T[i, j] + v[2] * T[i, j+1] + v[3] * T[i, j+2] + v[4] * T[i, j+3]; end      # the table's line at this across-scan place
            u0 = F((p.w[s] - FG.x0) / FG.hx)
            @inbounds for a in 1:na; u = u0 - ao[a]; i = floor(Int, u); 1 <= i <= FG.nx - 3 || continue; x = EPSF.cubic_weights(u - i); row[a] = x[1] * line[i] + x[2] * line[i+1] + x[3] * line[i+2] + x[4] * line[i+3]; out[s, a] = row[a]; end
        end
    end
    return out
end
images(p::Pix, as, bs) = reduce(hcat, [images!(zeros(p.n, length(as)), p, as, b, ones(p.n)) for b in bs])
"The whitening S^-1/2 at a reference scene [(a, b, share of the star's electrons), ...], as (1/sigma, E, g): x -> x/sigma - E g E' x/sigma; and ln det S."
function whitening(p::Pix, scene, nm::NoiseModel)
    P = zeros(p.n); Da = zeros(p.n); Db = zeros(p.n); t1 = zeros(p.n); t2 = zeros(p.n); nmod = isempty(p.modes) ? 0 : length(p.modes[1]); Mo = zeros(p.n, nmod)
    for (a, b, f) in scene
        P .+= f .* image!(t1, p, a, b); Da .+= f .* (image!(t1, p, a + 0.5, b) .- image!(t2, p, a - 0.5, b)); Db .+= f .* (image!(t1, p, a, b + 1.5) .- image!(t2, p, a, b - 1.5)) ./ 3
        for (q, r) in enumerate(p.rng), m in 1:nmod; S = p.modes[q][m]; for s in r; Mo[s, m] += f * EPSF.interp(S, SG, p.w[s] - a, p.z[s] - b); end; end
    end
    mu = p.E .* P; v = max.(mu, 0) .+ p.bg .+ 25 .+ (nm.frac .* mu) .^ 2 .+ (nm.floor .* p.E) .^ 2; is = 1 ./ sqrt.(v); nw = nmod == 0 ? 0 : min(nm.nw, nmod); Q = length(p.ks)
    oned = maximum(abs, p.z) == 0 || length(unique(round.(p.z))) <= length(p.rng); gw = nm.patch > 0 ? (-600.0:4nm.pw/3:600.0) : (0.0:-1.0); gz = oned ? (0.0:0.0) : (-900.0:4nm.pz/3:900.0); np = length(gw) * length(gz)
    B = zeros(p.n, (4 + nw) * Q + 3 + nmod + np)
    for (q, r) in enumerate(p.rng)
        o = (q - 1) * (4 + nw); B[r, o+1] .= p.bgs[q]; B[r, o+2] = nm.wflux .* mu[r]; B[r, o+3] = nm.wshift[1] .* p.E[r] .* Da[r]; B[r, o+4] = nm.wshift[2] .* p.E[r] .* Db[r]
        for m in 1:nw; B[r, o+4+m] = nm.wshape .* p.E[r] .* Mo[r, m]; end
    end
    o = (4 + nw) * Q; B[:, o+1] = nm.tflux .* mu; B[:, o+2] = nm.tshift .* p.E .* Db; B[:, o+3] = nm.tal .* p.E .* Da; for m in 1:nmod; B[:, o+3+m] = nm.tshape .* p.E .* Mo[:, m]; end
    o += 3 + nmod; amp = nm.patch * (oned ? 0.87 : 0.75)            # so that overlapping patches add up to a variance of patch^2
    for (jz, z0) in enumerate(gz), (jw, w0) in enumerate(gw); c = o + (jz - 1) * length(gw) + jw; @inbounds for s in 1:p.n; x = (p.w[s] - w0) / nm.pw; y = oned ? 0.0 : (p.z[s] - z0) / nm.pz; q = x^2 + y^2; q < 16 && (B[s, c] = amp * mu[s] * exp(-q / 2)); end; end
    Bw = is .* B; F = eigen(Symmetric(I + Bw' * Bw)); ok = F.values .> 1 + 1e-9; lam = F.values[ok]; E = (Bw * F.vectors[:, ok]) ./ sqrt.(lam' .- 1)
    return (; is, E, g=1 .- 1 ./ sqrt.(lam), logdet=sum(log, v) + sum(log, lam), mu)
end
white(W, X) = (Y = W.is .* X; Y .- W.E * (W.g .* (W.E' * Y)))

const HX, HY = 7.5, 45.0
"""
One transit compressed: the star's image near its reference place as a polynomial of its along-scan displacement (and across-scan place fixed), the
companion's as tables over its offset from the catalogue star. ln L(d, D, f) = c - |h|^2/2 + h.b + N_B (M - h.R) - N_B^2 V/2, h = N_A C mono(d) - h0.
"""
struct Comp3
    C::Matrix{Float64}; h0::Vector{Float64}; b::Vector{Float64}; W::Array{Float32,3}; x0::NTuple{2,Float64}; c::Float64
    sn::Float64; cs::Float64; ref::Float64; R::Float64; N::Float64; n::Int; chi2::Float64
end
function Comp3(p::Pix, nm; scene=[(0.0, 0.0, 1.0)], half=(700.0, 1100.0), R=40.0, deg=8, hx=HX, hy=HY)
    W = whitening(p, scene, nm); N = 1.0; a0 = scene[1][1]; b0 = scene[1][2]; us = collect(range(-1, 1; length=21))
    Tn = white(W, p.E .* images(p, a0 .+ R .* us, [b0])); X = [u^k for u in us, k in 0:deg]; P = (X \ Tn')'; F = qr(P); Q = Matrix(F.Q); C = Matrix(F.R)
    fA = scene[1][3]; h0 = fA .* C[:, 1]; r0 = white(W, p.y .- fA .* p.E .* image(p, a0, b0))      # exact at the reference; the polynomial only carries displacements from it
    # M = T'W r0, R = (W Q)'T, V = |T|^2 - sum h (E'T)^2, with T the companion's images over sigma: one across-scan line at a time
    xl = -half[1]:hx:half[1]; zl = -half[2]:hy:half[2]; K = size(C, 1); nx = length(xl); T = zeros(Float32, 2 + K, nx * length(zl)); back(X) = X .- W.E * (W.g .* (W.E' * X))
    LQ = Float32.(hcat(back(r0), back(Q))); Eh = Float32.(W.E .* sqrt.(W.g .* (2 .- W.g))'); Y = zeros(Float32, p.n, nx); G = zeros(Float32, size(Eh, 2), nx); O = zeros(Float32, K + 1, nx); fac = W.is .* p.E
    for (jz, zb) in enumerate(zl)
        images!(Y, p, xl, zb, fac); mul!(O, LQ', Y); mul!(G, Eh', Y)
        @inbounds for i in 1:nx; t = (jz - 1) * nx + i; T[1, t] = O[1, i]; T[2, t] = sum(abs2, view(Y, :, i)) - sum(abs2, view(G, :, i)); for k in 1:K; T[2+k, t] = O[1+k, i]; end; end
    end
    return Comp3(C, h0, Q' * r0, reshape(T, 2 + K, length(xl), length(zl)), (first(xl) / hx, first(zl) / hy), -(sum(abs2, r0) + W.logdet + p.n * log(2pi)) / 2, sind(p.psi), cosd(p.psi), a0, R, N, p.n, sum(abs2, r0))
end
@inline function lag6(u)
    a, b, c, d, e, f = u + 2, u + 1, u, u - 1, u - 2, u - 3
    (-b * c * d * e * f / 120, a * c * d * e * f / 24, -a * b * d * e * f / 12, a * b * c * e * f / 12, -a * b * c * d * f / 24, a * b * c * d * e / 120)
end
@inline function look3!(r, T, x0, w, z)
    a = w / HX - x0[1]; b = z / HY - x0[2]; i, j = floor(Int, a), floor(Int, b)
    (2 <= i <= size(T, 2) - 4 && 2 <= j <= size(T, 3) - 4) || return false
    wa, wb = lag6(a - i), lag6(b - j); fill!(r, 0.0)
    @inbounds for q in 1:6, p in 1:6; h = wa[p] * wb[q]; @simd for k in eachindex(r); r[k] += h * T[k, i-2+p, j-2+q]; end; end
    return true
end
"ln L of a transit for the star displaced by d along scan, a companion of flux ratio f at (Dw, Dz) from it; total light `s` times the catalogue's."
@inline function at(C::Comp3, d, Dw, Dz, f, s, h, r)
    NA = s / (1 + f); NB = s * f / (1 + f); u = (d - C.ref) / C.R; abs(u) <= 1.15 || return -Inf; K = length(C.h0); fill!(h, 0.0); pw = NA
    for m in 1:size(C.C, 2); @inbounds for k in 1:min(m, K); h[k] += C.C[k, m] * pw; end; pw *= u; end
    acc = 0.0
    if NB > 0
        look3!(r, C.W, C.x0, d + Dw, Dz) || return -Inf
        @inbounds @simd for k in 1:K; x = h[k] - C.h0[k]; acc += x * (C.b[k] - x / 2 - NB * r[k+2]); end
        return C.c + acc + NB * r[1] - NB^2 * r[2] / 2
    end
    @inbounds @simd for k in 1:K; x = h[k] - C.h0[k]; acc += x * (C.b[k] - x / 2); end
    return C.c + acc
end
"Profile over d from a start, with the Laplace term of a flat prior; returns (ln L, d)."
function profile(C, Dw, Dz, f, s, h, r; d=C.ref, e=1.0)
    lo, hi = C.ref - 1.1C.R + e, C.ref + 1.1C.R - e; d = clamp(d, lo, hi); l0 = at(C, d, Dw, Dz, f, s, h, r); cu = 1.0          # the range of the tables
    for _ in 1:12
        lp = at(C, d + e, Dw, Dz, f, s, h, r); lm = at(C, d - e, Dw, Dz, f, s, h, r); g = (lp - lm) / 2e; cu = -(lp - 2l0 + lm) / e^2
        isfinite(g) || return -Inf, d
        st = cu > 0 ? g / cu : sign(g) * 5.0; st = clamp(clamp(st, -15.0, 15.0), lo - d, hi - d); l1 = at(C, d + st, Dw, Dz, f, s, h, r)
        while !(l1 >= l0 - 1e-9) && abs(st) > 1e-3; st /= 2; l1 = at(C, d + st, Dw, Dz, f, s, h, r); end
        l1 >= l0 - 1e-9 || break; d += st; l0 = l1; abs(st) < 0.02 && break
    end
    return l0 - log(max(cu, 1e-2)) / 2, d
end
"Shape ln L of a star: companion at sky offset (da, dd) mas, ln flux ratio lf (-Inf: none), summed over transits."
function shape_ll(Cs, da, dd, lf, s=1.0; ds=nothing)
    h = zeros(16); r = zeros(18); ll = 0.0; f = exp(lf)
    for (t, C) in enumerate(Cs)
        K = length(C.h0); Dw = da * C.sn + dd * C.cs; Dz = -da * C.cs + dd * C.sn; l, d = profile(C, Dw, Dz, f, s, view(h, 1:K), view(r, 1:K+2); d=ds === nothing ? C.ref : ds[t]); ds === nothing || (ds[t] = d); ll += l
    end
    return ll
end

"The windows of chosen sources of an extractor file, and each one's transits (window indices) in time order."
with(nm::NoiseModel; kw...) = NoiseModel(; (k => getfield(nm, k) for k in fieldnames(NoiseModel))..., kw...)
function load_stars(file, ids; kw...)
    want = Set(Int64.(ids)); W = EPSF.load_windows([file]; verbose=false, agis=false, select=(c, s, star) -> [x in want for x in s("source_id")[star]], kw...); sid = W.stars["source_id"]
    pc, bp = W.stars["pseudocolour"], W.stars["bp_rp"]                       # no effective wavenumber (two-parameter and orbit solutions): pseudocolour, BP - RP, a solar-type star's
    for k in 1:length(W); isfinite(W.nu[k]) && continue; i = W.star[k]; W.nu[k] = isfinite(pc[i]) ? pc[i] : isfinite(bp[i]) ? nu_of_bprp(bp[i]) : 1.5; end
    out = Dict{Int64,Vector{Vector{Int}}}()
    for id in ids
        ks = [k for k in 1:length(W) if sid[W.star[k]] == id]; tr = Dict{Int64,Vector{Int}}(); for k in ks; push!(get!(tr, W.transit[k], Int[]), k); end
        out[id] = [sort(v; by=k -> W.ccd[k]) for v in sort(collect(values(tr)); by=v -> W.year[v[1]]) if length(v) >= 3]
    end
    return W, out
end
"Scan position angles [deg] of the windows, which EPSF.Windows does not keep."
function scan_angles(file, W)
    h5open(file) do f
        g = f["win"]; d = Dict(zip(zip(read(g["transit_id"]), read(g["star"]) .+ 1, read(g["ccd"])), read(g["scan_pos_angle"]))); [d[(W.transit[k], W.star[k], W.ccd[k])] for k in 1:length(W)]
    end
end
pixels_of(L, W, psi, trs) = [p for p in (Pix(L, W, ks, mean(psi[ks])) for ks in trs) if length(p.ks) >= 3]
