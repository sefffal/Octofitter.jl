# Each star's extra image variance along scan [mas^2] relative to the library, one number per star, with every transit's flux, place and shape free.
# An equal pair separated by s along scan adds s^2 / 4. usage: width.jl <modes> all <stars per class> <out.csv> [other window files]
args = copy(ARGS); include("stars.jl"); L = Lib3(; rows=rowsel, modes=args[1] == "1"); nm = NoiseModel(); per = parse(Int, args[3]); heldout(id) = (id >> 35) % 8 == 0
edges = (6.0, 9.0, 11.0, 12.9, 13.7, 14.5); rng = Xoshiro(31); files = filter(endswith(".h5"), readdir("$WINDIR/cal33"; join=true)); pool = [Tuple{String,Int64}[] for _ in 1:5]
for f in files; h5open(f) do h
    s = h["stars"]; id = read(s["source_id"]); G = read(s["phot_g_mean_mag"]); ok = heldout.(id) .& (read(s["ruwe"]) .< 1.2) .& (read(s["ipd_frac_multi_peak"]) .== 0) .& (read(s["astrometric_params"]) .> 3)
    for i in findall(ok), c in 1:5; edges[c] <= G[i] < edges[c+1] && push!(pool[c], (f, id[i])); end
end; end
pick = reduce(vcat, [shuffle(rng, sort(p))[1:min(c >= 4 ? 4per : per, end)] for (c, p) in enumerate(pool)]); for f in args[5:end]; append!(pick, [(f, id) for id in h5open(h -> read(h["stars/source_id"]), f)]); end
function widths(C)
    v = map(C) do c; X = c.C[:, 1:2]; w = c.C[:, 3] ./ c.R^2; A = X' * X; u = A \ (X' * w); (dot(w, c.b) - dot(u, X' * c.b), dot(w, w) - dot(u, X' * w)); end
    n = sum(first, v); d = sum(last, v); z = [a / sqrt(b) for (a, b) in v]; return n / d, 1 / sqrt(d), 1.4826median(abs.(z .- median(z))), [a / b for (a, b) in v]
end
io = open(args[4], "w"); println(io, "file,source_id,G,nu,ntransits,width,err,scatter_over_err,chi2n")
for f in unique(first.(pick))
    ids = [id for (g, id) in pick if g == f]; W, tr = load_stars(f, ids); psi = scan_angles(f, W)
    for id in ids
        P = pixels_of(L, W, psi, tr[id]); length(P) < 8 && continue; C = compress(P, nm, [[(0.0, 0.0, 1.0)] for _ in P]; half=(60.0, 360.0)); k = P[1].ks[1]; v, e, s, each = widths(C)
        println(io, join([basename(f), id, W.gmag[k], W.nu[k], length(P), v, e, s, sum(c.chi2 for c in C) / sum(c.n for c in C)], ",")); flush(io)
    end
end
