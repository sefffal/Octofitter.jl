# Does an error of the catalogue star's position reach the companion? The catalogue star is displaced on the sky by hand and the pair fitted again, with the star's across-scan
# place held to the catalogue (tshift = 3 mas, the default) and free (tshift = 60). usage: displaced.jl <modes> <rows|all> <out.csv> [<window file>:<source id>]...
args = copy(ARGS); include("stars.jl"); L = Lib3(; rows=rowsel, modes=args[1] == "1"); nm0 = NoiseModel()
io = open(args[3], "w"); println(io, "source_id,G,tshift,east,north,da,dd,e_da,e_dd,ratio,gain,chi2n,rounds")
for a in args[4:end]
    f, s = rsplit(a, ":"; limit=2); id = parse(Int64, s); W, tr = load_stars(f, [id]); psi = scan_angles(f, W); w0 = copy(W.wstar); z0 = copy(W.zstar); println(s, "  G ", W.gmag[tr[id][1][1]])
    for (e, n) in ((0.0, 0.0), (10.0, 0.0), (0.0, 10.0), (-20.0, 20.0)), ts in (3.0, 60.0)
        W.wstar .= w0 .+ e .* sind.(psi) .+ n .* cosd.(psi); W.zstar .= z0 .- e .* cosd.(psi) .+ n .* sind.(psi)
        P = pixels_of(L, W, psi, tr[id]); R = fit_companion(P, with(nm0; tshift=ts)); p = R.p
        @printf("   catalogue moved by %5.0f %5.0f  across-scan sd %3.0f  companion %7.1f %7.1f +- %.1f %.1f  ratio %.4f  gain %.0f  chi2/n %.2f  rounds %d\n", e, n, ts, p[1], p[2], R.e[1], R.e[2], exp(p[3]), R.gain, R.chi, R.rounds); flush(stdout)
        println(io, join((id, W.gmag[tr[id][1][1]], ts, e, n, p[1], p[2], R.e[1], R.e[2], exp(p[3]), R.gain, R.chi, R.rounds), ",")); flush(io)
    end
end
