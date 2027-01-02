# Light at every offset of single held-out stars: f_hat / sigma_f should be a unit normal. usage: nulls.jl <modes> <rows|all> <stars per G class> <out.h5> ["name=>(;noise settings), ..."]
# The flux ratio at a fixed offset is linear in the compressed tables once each transit's star flux and along-scan place are projected out.
args = copy(ARGS); include("stars.jl")
function light_map(Cs, xs)
    num = zeros(length(xs)); den = zeros(length(xs)); q1 = zeros(length(xs)); nt = zeros(length(xs))       # q1: the single transits' own (f/sigma)^2
    Threads.@threads for i in eachindex(xs)
        r = zeros(24); a, b = xs[i]
        for C in Cs
            K = length(C.h0); X = C.C[:, 1:2]; rr = view(r, 1:K+2); look3!(rr, C.W, C.x0, a * C.sn + b * C.cs, -a * C.cs + b * C.sn) || continue
            G = X' * X; v = X' * rr[3:end]; u = G \ v; a1 = rr[1] - dot(u, X' * C.b); d1 = rr[2] - dot(u, v); num[i] += a1; den[i] += d1; q1[i] += a1^2 / d1; nt[i] += 1
        end
    end
    return num ./ den, 1 ./ sqrt.(den), q1 ./ nt
end
L = Lib3(; rows=rowsel, modes=args[1] == "1"); NMS = length(args) > 4 ? [k => NoiseModel(; v...) for (k, v) in eval(Meta.parse("[" * args[5] * "]"))] : ["default" => NoiseModel()]; per = parse(Int, args[3]); heldout(id) = (id >> 35) % 8 == 0
edges = (5.0, 8.0, 10.0, 12.0, 13.0, 14.5); rng = Xoshiro(11); files = filter(endswith(".h5"), readdir("$WINDIR/cal33"; join=true)); pool = [Tuple{String,Int64}[] for _ in 1:5]
for f in files; h5open(f) do h
    s = h["stars"]; id = read(s["source_id"]); G = read(s["phot_g_mean_mag"]); ok = heldout.(id) .& (read(s["ruwe"]) .< 1.2) .& (read(s["ipd_frac_multi_peak"]) .== 0) .& (read(s["astrometric_params"]) .> 3)
    for i in findall(ok), c in 1:5; edges[c] <= G[i] < edges[c+1] && push!(pool[c], (f, id[i])); end
end; end
pick = [shuffle(rng, sort(p))[1:min(per, end)] for p in pool]; println("held-out single stars by class ", length.(pool)); out = h5open(args[4], "w")
xs = [(a, b) for a in -600.0:30:600 for b in -600.0:30:600 if 75 <= hypot(a, b) <= 600]; out["offsets"] = reduce(hcat, collect.(xs)); rho = [hypot(x...) for x in xs]; rings = ((75, 150), (150, 250), (250, 400), (400, 600))
for f in unique(first.(reduce(vcat, pick)))
    ids = [id for p in pick for (g, id) in p if g == f]; W, tr = load_stars(f, ids); psi = scan_angles(f, W)
    for id in ids
        t0 = time(); P = pixels_of(L, W, psi, tr[id]); length(P) < 8 && continue; G = W.gmag[P[1].ks[1]]
        for (nme, nm) in NMS
            C = compress(P, nm, [[(0.0, 0.0, 1.0)] for _ in P]); base = newton(p -> shape_ll(C, 0.0, 0.0, -Inf, p[1]), [1.0], [0.001])
            C = compress(P, nm, [[(d, 0.0, base[1][1])] for (d, _, _) in places(C, [0.0, 0.0, -Inf, base[1][1]])]); fh, sg, q1 = light_map(C, xs); z = fh ./ sg
            g = create_group(out, nme * "/" * string(id)); g["f"] = fh; g["s"] = sg; g["q1"] = q1; attrs(g)["G"] = G; attrs(g)["n"] = length(P); attrs(g)["chi2n"] = sum(c.chi2 for c in C) / sum(c.n for c in C)
            rms(r) = (i = findall(x -> r[1] <= x < r[2], rho); sqrt(mean(abs2, z[i]))); con(r) = (i = findall(x -> r[1] <= x < r[2], rho); -2.5log10(5 * sqrt(mean(abs2, fh[i]))))
            @printf("%-10s %-20d G %5.2f %3d tr %s chi2/n %.2f | rms of f/sigma at 75-150, 150-250, 250-400, 400-600 mas: %s (one transit: %s) | 5 x rms light as dG: %s | max |z| %.1f  %.0f s\n", nme, id, G, length(P), W.n_ac[P[1].ks[1]] == 1 ? "1-D" : "2-D", sum(c.chi2 for c in C) / sum(c.n for c in C), join([@sprintf("%4.1f", rms(r)) for r in rings], " "), join([@sprintf("%.1f", sqrt(mean(q1[findall(x -> r[1] <= x < r[2], rho)]))) for r in rings], " "), join([@sprintf("%4.1f", con(r)) for r in rings], " "), maximum(abs, z), time() - t0); flush(stdout)
        end
    end
end
close(out)
# summary: null_summary.py
