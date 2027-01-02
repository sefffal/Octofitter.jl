# The same for single stars, comparing like with like: the single star's reference image is moved to its own best place too, as the pair's is.
# usage: displaced_single.jl <modes> <rows|all> [<window file>:<source id>]...
args = copy(ARGS); include("stars.jl"); L = Lib3(; rows=rowsel, modes=args[1] == "1"); nm0 = NoiseModel()
single(Cs) = (ds = [C.ref for C in Cs]; r = newton(p -> shape_ll(Cs, 0.0, 0.0, -Inf, p[1]; ds=copy(ds)), [1.0], [0.001]); (r[1][1], r[2]))
function single_moved(P, nm; rounds=6)
    C = compress(P, nm, [[(0.0, 0.0, 1.0)] for _ in P]; half=(60.0, 360.0)); s, l0 = single(C); l = l0; h = zeros(16); r = zeros(18); k = 0; mv = 0.0
    for outer k in 1:rounds
        d = [(K = length(c.h0); profile(c, 0.0, 0.0, 0.0, s, view(h, 1:K), view(r, 1:K+2))[2]) for c in C]; mv = maximum(abs(d[i] - C[i].ref) for i in eachindex(C))
        mv < 0.3 && break; C = compress(P, nm, [[(x, 0.0, s)] for x in d]; half=(100.0, 360.0)); s, l = single(C)
    end
    return l0, l, k, mv
end
for a in args[3:end]
    f, t = rsplit(a, ":"; limit=2); id = parse(Int64, t); W, tr = load_stars(f, [id]); psi = scan_angles(f, W); w0 = copy(W.wstar); z0 = copy(W.zstar); println(t); flush(stdout)
    for (e, n) in ((0.0, 0.0), (10.0, 0.0), (0.0, 10.0), (-20.0, 20.0)), ts in (3.0, 60.0)
        W.wstar .= w0 .+ e .* sind.(psi) .+ n .* cosd.(psi); W.zstar .= z0 .- e .* cosd.(psi) .+ n .* sind.(psi)
        P = pixels_of(L, W, psi, tr[id]); nm = with(nm0; tshift=ts); R = fit_companion(P, nm); l0, l, k, mv = single_moved(P, nm)
        @printf("   catalogue moved by %5.0f %5.0f  across-scan sd %3.0f  gain as before %8.1f   with the single star's reference moved too %8.1f  (%d rounds, last move %.2f mas)  companion %.1f %.1f ratio %.4f\n", e, n, ts, R.gain, R.gain + l0 - l, k, mv, R.p[1], R.p[2], exp(R.p[3])); flush(stdout)
    end
end
