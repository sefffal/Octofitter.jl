# The 1-D windows' own correction to "2-D image summed across scan + expected shape": a profile per (fov, row, strip), fitted to the calibration stars'
# 1-D windows (held-out stars left out) with each transit's flux and place free. usage: build_1d.jl [transits per row] [iterations] [rows]
# One flux per transit, not per window: its strips see the star at different sub-pixel phases, which is what ties the table's flux at one phase to that at another.
include("shapefit.jl"); BLAS.set_num_threads(1); nt = length(ARGS) > 0 ? parse(Int, ARGS[1]) : 4000; NIT = length(ARGS) > 1 ? parse(Int, ARGS[2]) : 40; heldout(id) = (id >> 35) % 8 == 0
files = filter(endswith(".h5"), readdir("$WINDIR/cal33"; join=true)); const XN = [FG.x0 + (i - 1) * FG.hx for i in 1:FG.nx]
function row1d(f, r)
    L = Lib3(; rows=[(f, r)], oned=false)
    W = EPSF.load_windows(files; verbose=false, select=(c, s, star) -> (c("fov") .== f) .& (c("row") .== r) .& (s("phot_g_mean_mag")[star] .> 12.9) .& (s("ruwe")[star] .< 1.25) .& (s("ipd_frac_multi_peak")[star] .<= 1) .& .!heldout.(s("source_id"))[star])
    tr = Dict{Tuple{Int64,Int32},Vector{Int}}(); for k in 1:length(W); W.n_ac[k] == 1 && push!(get!(tr, (W.transit[k], W.star[k]), Int[]), k); end
    T = shuffle(Xoshiro(3), sort!([t for (t, v) in tr if length(v) >= 7])); T = T[1:min(nt, end)]; P = Vector{Pix}(undef, length(T)); Threads.@threads for i in eachindex(T); P[i] = Pix(L, W, tr[T[i]], 0.0); end; P = [p for p in P if length(p.ks) >= 6]
    dT = [zeros(FG.nx) for _ in 1:9]; d = zeros(length(P)); s = ones(length(P)); tabs = [Interp1(zeros(FG.nx)) for _ in 1:9]; before = after = NaN
    prof(p, x) = (m = zeros(p.n); for (q, rg) in enumerate(p.rng), i in rg; m[i] = EPSF.interp(p.tab[q], FG, p.w[i] - x, p.z[i]) + tabs[W.ccd[p.ks[q]]](p.w[i] - x); end; m)
    var(p, m) = (e = p.E .* m; (max.(e, 0) .+ p.bg .+ 25 .+ (0.015 .* e) .^ 2) ./ p.E .^ 2)
    for it in 1:NIT
        Threads.@threads for i in eachindex(P)
            p = P[i]; for _ in 1:3; m = prof(p, d[i]); dm = (prof(p, d[i] + 1) .- prof(p, d[i] - 1)) ./ 2; w = 1 ./ var(p, m); X = [m s[i] .* dm]; u = (X' * (w .* X)) \ (X' * (w .* (p.y ./ p.E))); s[i] = u[1]; d[i] += clamp(u[2], -10, 10); end
        end
        chi = median([(m = prof(p, d[i]); mean((p.y ./ p.E ./ s[i] .- m) .^ 2 ./ var(p, m))) for (i, p) in enumerate(P)]); it == 1 && (before = chi); after = chi; it == NIT && break; it in (1, 2, 5, 10, 20) && print(round(chi; digits=3), " ")
        A = [zeros(FG.nx, FG.nx) for _ in 1:9]; b = [zeros(FG.nx) for _ in 1:9]
        for (i, p) in enumerate(P)
            m = prof(p, d[i]); v = var(p, m); res = p.y ./ p.E ./ s[i] .- m
            for (q, rg) in enumerate(p.rng); c = W.ccd[p.ks[q]]; for k in rg
                abs(res[k]) < 6sqrt(v[k]) || continue; u = (p.w[k] - d[i] - FG.x0) / FG.hx; j = floor(Int, u); 1 <= j <= FG.nx - 3 || continue; cw = EPSF.cubic_weights(u - j)
                for a in 1:4; b[c][j+a-1] += cw[a] * res[k] / v[k]; for e in 1:4; A[c][j+a-1, j+e-1] += cw[a] * cw[e] / v[k]; end; end
            end; end
        end
        for c in 1:9      # row 4 has no ninth strip; a little smoothness where data are thin; no shift in it: that belongs to the star's place
            any(!iszero, b[c]) || continue; w = diag(A[c]); D2 = [i == j ? -2.0 : abs(i - j) == 1 ? 1.0 : 0.0 for i in 1:FG.nx, j in 1:FG.nx]; x = (A[c] + 0.02maximum(w) * 1e-2 * (D2' * D2) + 1e-6maximum(w) * I) \ b[c]
            t0 = [EPSF.interp(L.T["fov$(f)_row$(r)_af$(c)_g0_1d"][1], FG, v, 0.0) for v in XN]; g = [0; (t0[3:end] .- t0[1:end-2]) ./ 2FG.hx; 0]; x .-= g .* (dot(g, w .* x) / dot(g, w .* g)); dT[c] = vec(bandlimit(reshape(dT[c] .+ x, :, 1), FG.hx, FG.hy; pz=0.0)); tabs[c] = Interp1(dT[c])
        end
    end
    h5open("$LIBDIR/v3/oned_fov$(f)_row$(r).h5", "w") do h; h["x"] = XN; for c in 1:9; haskey(L.T, "fov$(f)_row$(r)_af$(c)_g0_1d") || continue; h["af$(c)"] = dT[c] .* median(s) .+ [EPSF.interp(L.T["fov$(f)_row$(r)_af$(c)_g0_1d"][1], FG, v, 0.0) for v in XN] .* (median(s) - 1) .* any(!iszero, dT[c]); end; h["flux"] = [median(s)]; end
    @printf("fov %d row %d: %d transits, chi2/n %.2f -> %.2f, median flux over catalogue %.4f, star place median %.2f mas\n", f, r, length(P), before, after, median(s), median(d)); flush(stdout)
end
struct Interp1; v::Vector{Float64}; end
(t::Interp1)(x) = (u = (x - FG.x0) / FG.hx; j = floor(Int, u); 1 <= j <= FG.nx - 3 ? sum(EPSF.cubic_weights(u - j) .* view(t.v, j:j+3)) : 0.0)
for f in 1:2, r in 1:7; (length(ARGS) < 3 || "$f$r" in split(ARGS[3], ",")) || continue; isfile("$LIBDIR/v3/oned_fov$(f)_row$(r).h5") || row1d(f, r); end
