# The same shape fits on other window files: every star of each file. usage: extra.jl <modes> <rows|all> <out.csv> file.h5 ...
args = copy(ARGS); include("stars.jl")
L = Lib3(; rows=rowsel, modes=args[1] == "1"); nm = args[1] == "1" ? NoiseModel() : NoiseModel(; frac=0.05, floor=1e-4)
io = open(args[3], "w"); println(io, "file,source_id,G,ntransits,da,dd,ratio,scale,e_da,e_dd,e_lnratio,gain_single_cov,gain,chi2n")
for f in args[4:end]
    ids = h5open(h -> read(h["stars/source_id"]), f); W, tr = load_stars(f, ids); psi = scan_angles(f, W)
    for id in ids
        t0 = time(); P = pixels_of(L, W, psi, tr[id]); length(P) < 8 && continue; G = W.gmag[P[1].ks[1]]; R = fit_companion(P, nm); p = R.p
        @printf("%-14s %-20d G %5.2f %3d tr  chi2/n %5.2f  %2d rounds  gain %8.1f (at single's S %8.1f)  rho %6.1f PA %6.1f  dG %5.2f +- %.2f  scale %.3f  %.0f s\n", basename(f), id, G, length(P), R.chi, R.rounds, R.gain, R.gain0, hypot(p[1], p[2]), mod(atand(p[1], p[2]), 360), -1.0857p[3], 1.0857R.e[3], p[4], time() - t0); flush(stdout)
        println(io, join([basename(f), id, G, length(P), p[1], p[2], exp(p[3]), p[4], R.e..., R.gain0, R.gain, R.chi][1:14], ",")); flush(io)
    end
end
