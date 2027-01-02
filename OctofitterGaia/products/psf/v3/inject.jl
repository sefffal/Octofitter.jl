# Companions added to the windows of real single stars, then found blind by the same search. usage: inject.jl <modes> all <stars per G class> <out.csv>
args = copy(ARGS); include("stars.jl"); L = Lib3(; rows=rowsel, modes=args[1] == "1"); nm = NoiseModel(); per = parse(Int, args[3]); heldout(id) = (id >> 35) % 8 == 0
edges = (6.0, 8.0, 10.0, 12.0, 13.0, 14.5); rng = Xoshiro(23); files = filter(endswith(".h5"), readdir("$WINDIR/cal33"; join=true)); pool = [Tuple{String,Int64}[] for _ in 1:5]
for f in files; h5open(f) do h
    s = h["stars"]; id = read(s["source_id"]); G = read(s["phot_g_mean_mag"]); ok = heldout.(id) .& (read(s["ruwe"]) .< 1.2) .& (read(s["ipd_frac_multi_peak"]) .== 0) .& (read(s["astrometric_params"]) .> 3)
    for i in findall(ok), c in 1:5; edges[c] <= G[i] < edges[c+1] && push!(pool[c], (f, id[i])); end
end; end
pick = [shuffle(rng, sort(p))[1:min(per, end)] for p in pool]; io = open(args[4], "w"); println(io, "source_id,G,ntransits,rho,pa,dG,found_rho,found_pa,found_dG,miss,e_da,e_dd,e_lnf,z_da,z_dd,z_lnf,gain,gain_null,found")
const GRID = ((110.0, (3.0, 5.0, 6.0, 7.0)), (200.0, (5.0, 6.5, 8.0)), (320.0, (5.0, 7.5, 9.0)), (500.0, (6.0, 8.5, 10.0)))
for f in unique(first.(reduce(vcat, pick)))
    ids = [id for p in pick for (g, id) in p if g == f]; W, tr = load_stars(f, ids); psi = scan_angles(f, W)
    for id in ids
        P = pixels_of(L, W, psi, tr[id]); length(P) < 8 && continue; G = W.gmag[P[1].ks[1]]; sc = [[(0.0, 0.0, 1.0)] for _ in P]; C0 = compress(P, nm, sc); b0, base0, = search(C0); g0 = b0.l - base0
        @printf("%-20d G %5.2f %3d tr %s  best false companion: gain %.0f at %.0f mas, dG %.1f\n", id, G, length(P), W.n_ac[P[1].ks[1]] == 1 ? "1-D" : "2-D", g0, hypot(b0.p[1], b0.p[2]), -1.0857b0.p[3])
        for (rho, dgs) in GRID, dg in dgs
            G + dg > 21.5 && continue; pa = 360rand(rng); a, b = rho * sind(pa), rho * cosd(pa); fr = 10^(-0.4dg)
            P2 = [(x = p.E .* fr .* image(p, a * sind(p.psi) + b * cosd(p.psi), -a * cosd(p.psi) + b * sind(p.psi)); y = p.y .+ x .+ sqrt.(max.(x, 0)) .* randn(rng, p.n); Pix(p.ks, p.n, p.rng, p.w, p.z, y, p.bg, p.E, p.bgs, p.tab, p.modes, p.psi)) for p in P]
            C = compress(P2, nm, sc); s, base, = search(C); q = s.p; miss = hypot(q[1] - a, q[2] - b); ok = miss < max(25.0, 0.15rho)
            @printf("    %3.0f mas dG %4.1f: %s gain %9.1f  found %5.1f mas off, dG %5.2f | (found - true)/sigma: %5.1f %5.1f %5.1f\n", rho, dg, ok ? "yes" : "no ", s.l - base, miss, -1.0857q[3], (q[1] - a) / s.e[1], (q[2] - b) / s.e[2], (q[3] - log(fr)) / s.e[3]); flush(stdout)
            println(io, join((id, G, length(P), rho, pa, dg, hypot(q[1], q[2]), mod(atand(q[1], q[2]), 360), -1.0857q[3], miss, s.e[1], s.e[2], s.e[3], (q[1] - a) / s.e[1], (q[2] - b) / s.e[2], (q[3] - log(fr)) / s.e[3], s.l - base, g0, Int(ok)), ",")); flush(io)
        end
    end
end
