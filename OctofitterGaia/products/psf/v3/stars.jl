# Companion fits from the image shape alone. usage: stars.jl <modes: 1|0> <rows|all> <which: pair|single|all> [out.csv]
include("shapefit.jl"); BLAS.set_num_threads(1)
const rowsel = ARGS[2] == "all" ? [(f, r) for f in 1:2 for r in 1:7] : [(parse(Int, x[1]), parse(Int, x[2])) for x in split(ARGS[2], ",")]
function newton(fun, p, h; iters=30, tol=1e-3)
    n = length(p); l = fun(p); H = zeros(n, n); lam = 1e-3
    for _ in 1:iters
        E = Diagonal(h); up = [fun(p .+ E[:, i]) for i in 1:n]; dn = [fun(p .- E[:, i]) for i in 1:n]; g = (up .- dn) ./ 2
        for i in 1:n, j in 1:i; H[i, j] = H[j, i] = i == j ? up[i] - 2l + dn[i] : (fun(p .+ E[:, i] .+ E[:, j]) - up[i] - up[j] + l); end
        A = -Symmetric(H); ev = eigen(A); ok = false; l0 = l
        for _ in 1:8
            st = ev.vectors * ((ev.vectors' * g) ./ (abs.(ev.values) .+ lam * maximum(abs, ev.values))); m = maximum(abs.(st) ./ 40); m > 1 && (st ./= m); q = p .+ h .* st; lq = fun(q)
            lq > l ? (p = q; l = lq; lam = max(lam / 10, 1e-9); ok = true; break) : (lam = max(10lam, 1e-6))
        end
        (!ok || l - l0 < tol) && break
    end
    C = try inv(-Symmetric(H)) catch; fill(NaN, n, n) end
    return p, l, h .* sqrt.(max.(diag(C), 0))
end
compress(P, nm, scenes; kw...) = (C = Vector{Comp3}(undef, length(P)); Threads.@threads :dynamic for i in eachindex(P); C[i] = Comp3(P[i], nm; scene=scenes[i], kw...); end; C)
"The best companion: a grid over offset and flux ratio, then a climb from the best few, in the tables `Cs`."
function search(Cs; rmax=600.0, step=30.0, lfs=log.((0.002, 0.006, 0.02, 0.06, 0.2, 0.6)))
    ds0 = [C.ref for C in Cs]; s1 = [newton(p -> shape_ll(Cs, 0.0, 0.0, -Inf, p[1]; ds=copy(ds0)), [1.0], [0.001])...]; base = s1[2]; xs = [(a, b) for a in -rmax:step:rmax for b in -rmax:step:rmax if 60 <= hypot(a, b) <= rmax]
    G = fill(-Inf, length(xs)); J = zeros(Int, length(xs))
    Threads.@threads :dynamic for i in eachindex(xs); ds = copy(ds0); for (j, lf) in enumerate(lfs); l = shape_ll(Cs, xs[i]..., lf, s1[1][1]; ds); l > G[i] && (G[i] = l; J[i] = j); end; end
    o = sortperm(G; rev=true); picks = Int[]; for i in o; all(k -> hypot(xs[i][1] - xs[k][1], xs[i][2] - xs[k][2]) > 70, picks) && push!(picks, i); length(picks) == 6 && break; end
    best = (; p=[0.0, 0.0, -Inf, s1[1][1]], l=base, e=zeros(4)); L_ = ReentrantLock()
    Threads.@threads :dynamic for i in picks; p, l, e = newton(q -> shape_ll(Cs, q[1], q[2], q[3], q[4]; ds=copy(ds0)), [xs[i]..., lfs[J[i]], s1[1][1]], [1.0, 1.0, 0.02, 0.001]); lock(() -> l > best.l && (best = (; p, l, e)), L_); end
    return best, base, xs, G .- base
end
function places(Cs, p); h = zeros(16); r = zeros(18); [(Dw = p[1] * C.sn + p[2] * C.cs; Dz = -p[1] * C.cs + p[2] * C.sn; K = length(C.h0); (profile(C, Dw, Dz, exp(p[3]), p[4], view(h, 1:K), view(r, 1:K+2))[2], Dw, Dz)) for C in Cs]; end
scenes_of(pl, p) = [[(d, 0.0, p[4] / (1 + exp(p[3]))), (d + Dw, Dz, p[4] * exp(p[3]) / (1 + exp(p[3])))] for (d, Dw, Dz) in pl]
"Light in the windows over what the scene puts there at scale 1: the median over windows."
closure(P, scs) = median([(m = sum(sc -> sc[3] .* image(p, sc[1], sc[2]), scs[i]); sum(view(p.y, r)) / (p.E[r[1]] * sum(view(m, r)))) for (i, p) in enumerate(P) for r in p.rng])
"""
ln L of the single star with its reference image moved to its own best along-scan place in every transit, as `fit_companion` does for the pair. Without that, an error
of the catalogue position counts against the single star alone and looks like a companion (displaced.jl).
"""
function single_star(P, nm; rounds=6)
    single(Cs) = (d0 = [q.ref for q in Cs]; fit = newton(p -> shape_ll(Cs, 0.0, 0.0, -Inf, p[1]; ds=copy(d0)), [1.0], [0.001]); (fit[1][1], fit[2]))
    C = compress(P, nm, [[(0.0, 0.0, 1.0)] for _ in P]; half=(60.0, 360.0)); s, l = single(C); h = zeros(16); r = zeros(18)
    for _ in 1:rounds
        d = [(K = length(c.h0); profile(c, 0.0, 0.0, 0.0, s, view(h, 1:K), view(r, 1:K+2))[2]) for c in C]; maximum(abs(d[i] - C[i].ref) for i in eachindex(C)) < 0.3 && break
        C = compress(P, nm, [[(x, 0.0, s)] for x in d]; half=(100.0, 360.0)); s, l = single(C)
    end
    return l
end
"""
Search at the single star's covariance, then move the reference scene to the solution and climb again until it stays. `gain` is ln L of the pair less ln L of
the single star, each with the covariance of its own scene; `chi` is chi2 per sample at the solution.
"""
function fit_companion(P, nm; rounds=12)
    C0 = compress(P, nm, [[(0.0, 0.0, 1.0)] for _ in P]); b, base, xs, G = search(C0); gain0 = b.l - base; p = copy(b.p); e = b.e; gain = gain0; n = sum(q.n for q in P)
    isfinite(p[3]) || return (; p, e, gain0, gain, chi=sum(C.chi2 for C in C0) / n, rounds=0, C0, xs, G)
    k = 0; base = single_star(P, nm)
    for outer k in 1:rounds
        pl = places(C0, p); p[4] = closure(P, scenes_of(pl, [p[1:3]; 1.0])); C1 = compress(P, nm, scenes_of(pl, p)); q, l, e = newton(x -> shape_ll(C1, x...), p, [0.5, 0.5, 0.01, 0.001]); gain = l - base; C0 = C1
        done = hypot(q[1] - p[1], q[2] - p[2]) < 0.5 && abs(q[3] - p[3]) < 0.02; p = q; done && break
    end
    pl = places(C0, p); sc = scenes_of(pl, p); chi = sum(i -> (w = whitening(P[i], sc[i], nm); sum(abs2, white(w, P[i].y .- w.mu))), eachindex(P)) / n
    return (; p, e, gain0, gain, chi, rounds=k, C0, xs, G)
end
if abspath(PROGRAM_FILE) == @__FILE__
    L = Lib3(; rows=rowsel, modes=ARGS[1] == "1"); nm = ARGS[1] == "1" ? NoiseModel() : NoiseModel(; frac=0.05, floor=1e-4); which = ARGS[3]; old = h5open("$WINDIR/../out/targets_v1.h5")
    rows = [split(l, ",") for l in readlines("$WINDIR/targets/targets.csv")[2:end]]; io = length(ARGS) > 3 ? open(ARGS[4], "w") : devnull; println(io, "source_id,kind,G,ntransits,da,dd,ratio,scale,e_da,e_dd,e_lnratio,gain_single_cov,gain,chi2n,cat_da,cat_dd,cat_ratio,v1_da,v1_dd,v1_ratio")
    for reg in ("1021", "0011", "5233")
        sel = [r for r in rows if r[1] == reg && (which == "all" || r[4] == which)]; f = "$WINDIR/targets/$reg.h5"; W, tr = load_stars(f, [parse(Int64, r[2]) for r in sel]); psi = scan_angles(f, W)
        for r in sel
            id = parse(Int64, r[2]); t0 = time(); P = pixels_of(L, W, psi, tr[id]); R = fit_companion(P, nm); a = attrs(old[r[2]]); p = R.p; cat = (NaN, NaN, NaN); v1 = (NaN, NaN, NaN)
            if r[4] == "pair"; t = a["truth"]; cat = (t[1], t[2], t[3]); v = a["fit"]; v1 = (v[1], v[2], v[3]); end
            @printf("%-20s %-6s G %5.2f %3d tr  chi2/n %5.2f  %2d rounds  gain %8.1f (at single's S %8.1f)  offset %7.1f %7.1f +- %.1f %.1f  ratio %.4f +- %.4f  scale %.3f | DR4 %7.1f %7.1f %.3f | v1 %7.1f %7.1f %.3f  %.0f s\n", r[2], r[4], parse(Float64, r[5]), length(P), R.chi, R.rounds, R.gain, R.gain0, p[1], p[2], R.e[1], R.e[2], exp(p[3]), exp(p[3]) * R.e[3], p[4], cat..., v1..., time() - t0); flush(stdout)
            println(io, join([r[2], r[4], r[5], length(P), p[1], p[2], exp(p[3]), p[4], R.e[1], R.e[2], R.e[3], R.gain0, R.gain, R.chi, cat..., v1...], ",")); flush(io)
        end
    end
end
