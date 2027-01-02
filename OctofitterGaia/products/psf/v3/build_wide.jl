# Wide tables of every (field of view, CCD row): one pooled over strips, then one per AF strip on top of it, then the change with colour.
#   julia -t N build_wide.jl <out dir>
# Per fov<f>_row<r>_af<s>: T[n, i, j], n = 1 the fraction of the star's light in one pixel at nu_eff = 1.50, n = 2 its change per 0.1 um^-1; hits (weight of the data per node).
include(joinpath(@__DIR__, "..", "EPSF.jl")); using .EPSF; include("wide.jl"); include("wings.jl")
BLAS.set_num_threads(1)
function colour_term(W, ks, T1)
    f = fit_wide(W, ks; tmpl=T1, colour_of=true, smooth=10.0, ridge=2.0, passes=2)
    return f.T
end
"T1 and T2 by alternation: T1 is fitted to data with x T2 taken out by moving each star to nu = NU_REF."
function fit_strip(W, ks, base)
    f = fit_wide(W, ks; tmpl=base, smooth=3.0, ridge=0.2)
    T2 = colour_term(W, ks, f.T)
    xm = mean(EPSF.colour(W.nu[k]) for k in ks)            # T1 above is the image at the mean colour
    T1 = f.T .- xm .* T2
    T2b = colour_term(W, ks, T1)
    return T1, T2b, f
end
function main(out)
    mkpath(out); t0 = time(); lk = ReentrantLock(); rep = Dict{String,Any}()
    for fov in 1:2, row in 1:7
        sel(c, s) = (c("fov") .== fov) .& (c("row") .== row) .& (s("G")[Int.(c("star")) .+ 1] .> 5.5)
        W = EPSF._concat([first(load_wide("$WINDIR/wide/$x.h5"; select=sel)) for x in ("near25", "gt5")])
        rng = Xoshiro(10fov + row); stars = unique(W.star); test = Set(shuffle(rng, stars)[1:length(stars)÷6])
        tr = [k for k in 1:length(W) if !(W.star[k] in test)]; base = fit_wide(W, tr).T
        strips = sort(unique(W.ccd)); R = Vector{Any}(undef, length(strips))
        Threads.@threads :greedy for q in eachindex(strips)
            s = strips[q]; T1, T2, f = fit_strip(W, [k for k in tr if W.ccd[k] == s], base)
            te = [k for k in 1:length(W) if W.star[k] in test && W.ccd[k] == s && W.n_ac[k] > 1]
            # held-out: each window against its own colour's table
            C = [Float64[] for _ in 1:4]
            for k in te
                x = EPSF.colour(W.nu[k]); M = wide_model(T1, WG, W, k) .+ x .* wide_model(T2, WG, W, k); m = EPSF.sample_mask(W, k)
                for i in 1:W.n_al[k], j in 1:W.n_ac[k]
                    (m[j, i] && !isnan(M[j, i]) && M[j, i] > 0) || continue
                    b = searchsortedlast([250, 450, 600, 1100, 1500], abs(W.w0[k] + (i - 1) * W.dw[k])); (1 <= b <= 4 && abs(W.z0[k] + (j - 1) * W.dz[k]) < 800) || continue
                    push!(C[b], (W.samples[j, i, k] - W.background[k]) / (W.electrons[k] * M[j, i]))
                end
            end
            R[q] = (; s, T1, T2, hits=f.hits, stats=f.stats, held=[length(c) < 100 ? (NaN, NaN, length(c)) : (median(c), 1.4826 * median(abs.(c .- median(c))), length(c)) for c in C])
        end
        h5open("$out/wide_fov$(fov)_row$(row).h5", "w") do f
            a = attributes(f); a["nu_ref"] = EPSF.NU_REF; a["what"] = "fraction of the star's light in one 59 x 177 mas pixel, before the across-scan smear"
            for r in R
                g = create_group(f, "fov$(fov)_row$(row)_af$(r.s)"); g["x0"], g["hx"], g["y0"], g["hy"] = WG.x0, WG.hx, WG.y0, WG.hy
                g["T"] = Float32.(permutedims(cat(r.T1, r.T2; dims=3), (3, 1, 2))); g["hits"] = Float32.(r.hits)
            end
        end
        @printf("fov %d row %d: %d windows, %d stars (%.0f s)\n", fov, row, length(W), length(stars), time() - t0)
        for r in R; println("   af$(r.s) chi2/n ", round(r.stats.chi2; digits=2), " clipped ", round(r.stats.clipped; digits=4), "; held-out data/model, |z|<800, |w| 250-450, 450-600, 600-1100, 1100-1500: ", join([@sprintf("%.3f ±%.2f (%d)", h...) for h in r.held], "  ")); end
        flush(stdout)
    end
end
main(ARGS[1])
