# The companion's offset in equal time slices of the mission, each fitted on its own. usage: slices.jl <modes> <rows|all> <n slices> <region:source id>...
args = copy(ARGS); include("stars.jl"); L = Lib3(; rows=rowsel, modes=args[1] == "1"); nm = NoiseModel(); ns = parse(Int, args[3])
cat = Dict(l[2] => l for l in (split(l, ",") for l in readlines("$WINDIR/targets/targets.csv")[2:end]))
for a in args[4:end]
    reg, s = split(a, ":"); id = parse(Int64, s); f = "$WINDIR/targets/$reg.h5"; W, tr = load_stars(f, [id]); psi = scan_angles(f, W); P = pixels_of(L, W, psi, tr[id]); t = [W.year[p.ks[1]] for p in P]; o = sortperm(t)
    println(s, "  G ", cat[s][5], "  companion parallax ", cat[s][11], "  DR4 separation ", cat[s][7])
    for c in 1:ns
        i = o[(c-1)*length(o)÷ns+1:c*length(o)÷ns]; R = fit_companion(P[i], nm)
        @printf("   %.2f (%.2f to %.2f) %3d tr  offset %7.1f %7.1f +- %.1f %.1f  ratio %.4f  scale %.3f  chi2/n %.2f  rounds %d\n", mean(t[i]), t[i[1]], t[i[end]], length(i), R.p[1], R.p[2], R.e[1], R.e[2], exp(R.p[3]), R.p[4], R.chi, R.rounds); flush(stdout)
    end
end
