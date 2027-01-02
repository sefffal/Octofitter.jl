# Shape modes of every (field of view, CCD row), their expected coefficients, and the spread about them.
#   julia -t N build_modes.jl <library dir> [modes = 16]        (needs wide_fov*_row*.h5 there and the v2 tables)
# modes_fov<f>_row<r>.h5:  af<s>/S [m, i, j]  modes on MG, a coefficient of one = one standard deviation about the expectation
#                          B [term, m]        expected coefficients: design(year, AC pixel, nu_eff, G) * B
# Stars with heldout(source_id) (one sky pixel in eight) are in no mode or expectation: they are the test set.
include(joinpath(@__DIR__, "..", "EPSF.jl")); using .EPSF; include("wide.jl"); include("wings.jl"); include("modes3.jl")
BLAS.set_num_threads(1)
heldout(id) = (id >> 35) % 8 == 0
const NT, T0, T1 = 48, 2014.75, 2020.1
"Regressors of the expected coefficients: linear interpolation in time times Legendre 0-2 in the across-scan pixel, then colour and magnitude."
function shape_terms(year, mu, nu, G)
    m = (mu - 1000) / 1000; x = EPSF.colour(nu); g = (clamp(G, 5.0, 15.0) - 11) / 2
    t = clamp((year - T0) / (T1 - T0), 0, 1) * (NT - 1); i = clamp(floor(Int, t), 0, NT - 2); tv = zeros(NT); tv[i+1] = 1 - (t - i); tv[i+2] = t - i
    return [tv; tv .* m; tv .* ((3m^2 - 1) / 2); (5m^3 - 3m) / 2; x; x^2; x * m; g; g^2]
end
function main(dir, M)
    files = filter(endswith(".h5"), readdir("$WINDIR/cal33"; join=true)); t0 = time()
    for fov in 1:2, row in 1:7
        out = "$dir/modes_fov$(fov)_row$(row).h5"; isfile(out) && continue
        C = EPSF.load_windows(files; verbose=false, select=(col, scol, star) -> (col("fov") .== fov) .& (col("row") .== row) .& (scol("ruwe")[star] .< 1.25) .& (scol("ipd_frac_multi_peak")[star] .<= 2))
        lib = spliced_library(fov, row; wide=dir); strips = sort(unique(C.ccd)); rng = Xoshiro(100fov + row); sid = C.stars["source_id"]
        byt = Dict{Int64,Vector{Int}}(); for k in 1:length(C); (C.n_ac[k] > 1 && haskey(lib, device(C, k))) && push!(get!(byt, C.transit[k], Int[]), k); end
        full = sort!([t for (t, v) in byt if length(v) >= length(strips) - 2]); ishold(t) = heldout(sid[C.star[byt[t][1]]])
        tr = shuffle(rng, [t for t in full if !ishold(t)]); te = shuffle(rng, [t for t in full if ishold(t)])
        kk(T) = reduce(vcat, [byt[t] for t in T]); firsts(R) = (f = zeros(Int, maximum(R.grp)); for (q, g) in enumerate(R.grp); f[g] == 0 && (f[g] = R.ks[q]); end; f)
        R = resid(C, kk(tr[1:min(6000, end)]), lib, strips); fit = fit_modes_gs(C, R, length(strips), M; iterations=14, verbose=false, tol=3e-3); R = nothing; GC.gc()
        P = Matrix(0.1I, M, M); nall = min(24000, length(tr)); H = nothing; Y = nothing
        for part in Iterators.partition(1:nall, 8000)                       # expected coefficients from many more transits, in memory-sized parts
            r = resid(C, kk(tr[part]), lib, strips); c = coefficients(mode_values(fit.S, C, r), r; prior=P); ok = findall(c.ns .> 0); f = firsts(r)
            X = reduce(hcat, [shape_terms(C.year[k], C.mu[k], C.nu[k], C.gmag[k]) for k in f[ok]])'; H = H === nothing ? X' * X : H + X' * X; Y = Y === nothing ? X' * c.c[ok, :] : Y + X' * c.c[ok, :]
        end
        B = (H + 3.0I) \ Y
        Rt = resid(C, kk(te[1:min(3000, end)]), lib, strips); ft = firsts(Rt); u = mode_values(fit.S, C, Rt); f0 = coefficients(0 .* u, Rt); fc = coefficients(u, Rt; prior=P)
        ok = findall(fc.ns .> 0); X = reduce(hcat, [shape_terms(C.year[k], C.mu[k], C.nu[k], C.gmag[k]) for k in ft])'; D = (fc.c .- X*B)[ok, :]
        r2 = [1 - sum(abs2, D[:, m]) / sum(abs2, fc.c[ok, m]) for m in 1:M]
        # robust spread about the expectation, then rotate so that it is the unit matrix, largest light first
        keep = vec(sum(abs2, D ./ (1.4826 .* median(abs.(D); dims=1)); dims=2)) .< 4M; V = D[keep, :]' * D[keep, :] ./ count(keep); L = cholesky(Symmetric(V)).L
        pw = zeros(M, M); for d in eachindex(strips), a in 1:M, b in 1:M; pw[a, b] += sum(fit.S[d][a] .* fit.S[d][b]); end
        Q = eigen(Symmetric(L' * pw * L); sortby=x -> -x).vectors; A = L * Q; S = [[sum(A[t, m] * fit.S[d][t] for t in 1:M) for m in 1:M] for d in eachindex(strips)]; Bn = B * inv(A)'
        mean_te = X * Bn; u = mode_values(S, C, Rt); f1 = coefficients(u, Rt; prior=I, mean0=mean_te); f2 = coefficients(u, Rt; prior=Matrix(0.01I, M, M))
        h5open(out, "w") do f
            a = attributes(f); a["NT"], a["T0"], a["T1"] = NT, T0, T1; a["what"] = "S: change of the fraction of light per sample (AF1: 2 pixels, else 1) per unit coefficient, before the smear"; f["B"] = Bn
            for (n, v) in (("x0", MG.x0), ("hx", MG.hx), ("y0", MG.y0), ("hy", MG.hy)); a[n] = v; end
            for (d, s) in enumerate(strips); f["af$s/S"] = Float32.(permutedims(cat(S[d]...; dims=3), (3, 1, 2))); end
        end
        sc(f) = sum(f.chi) / sum(f.ns)
        @printf("fov %d row %d: %d transits, train chi2/n %.2f; held-out (%d): none %.2f, %d modes %.2f; ln marginal likelihood per transit over none: %.0f with expected shapes, %.0f with wide zero-mean priors; predicted share %s (%.0f s)\n", fov, row, length(full), fit.h[end], length(ok), sc(f0), M, sc(f1),
            mean(f1.logml[ok] .- f0.logml[ok]), mean(f2.logml[ok] .- f0.logml[ok]), join([@sprintf("%.2f", r) for r in r2], " "), time() - t0); flush(stdout)
        C = nothing; lib = nothing; GC.gc()
    end
end
main(ARGS[1], length(ARGS) > 1 ? parse(Int, ARGS[2]) : 16)
