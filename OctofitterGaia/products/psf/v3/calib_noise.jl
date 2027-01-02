# The widths of NoiseModel that maximise the marginal likelihood of single held-out stars, one at a time. usage: calib_noise.jl rows(e.g. 11,12) [transits]
include("shapefit.jl"); BLAS.set_num_threads(1)
rows = [(parse(Int, x[1]), parse(Int, x[2])) for x in split(ARGS[1], ",")]; nt = length(ARGS) > 1 ? parse(Int, ARGS[2]) : 240
heldout(id) = (id >> 35) % 8 == 0
L = Lib3(; rows); files = filter(endswith(".h5"), readdir("$WINDIR/cal33"; join=true))
W = EPSF.load_windows(files[1:3:end]; verbose=false, select=(c, s, star) -> [(f, r) in rows for (f, r) in zip(c("fov"), c("row"))] .& heldout.(s("source_id"))[star] .& (s("ruwe")[star] .< 1.25) .& (s("ipd_frac_multi_peak")[star] .<= 2))
tr = Dict{Tuple{Int64,Int32},Vector{Int}}(); for k in 1:length(W); push!(get!(tr, (W.transit[k], W.star[k]), Int[]), k); end
full = sort!([t for (t, v) in tr if length(v) >= 7]); rng = Xoshiro(5); cls(t) = (g = W.gmag[tr[t][1]]; g < 9 ? 1 : g < 11 ? 2 : g < 13 ? 3 : 4)
sets = [shuffle(rng, [t for t in full if cls(t) == c]) for c in 1:4]; println("held-out transits by class (G<9, 9-11, 11-13, 13-14.5): ", length.(sets))
P = [[Pix(L, W, tr[t], 0.0) for t in s[1:min(nt ÷ 4, end)]] for s in sets]
function ev(p, nm); w = whitening(p, [(0.0, 0.0, 1.0)], nm); r = white(w, p.y .- w.mu); return -(sum(abs2, r) + w.logdet) / 2, sum(abs2, r) / p.n; end
function score(nm)
    out = map(P) do ps
        v = Vector{NTuple{2,Float64}}(undef, length(ps)); Threads.@threads for i in eachindex(ps); v[i] = ev(ps[i], nm); end; v
    end
    return out
end
base = NoiseModel(; tal=5.0); ref = score(base); oneinn = [ps[1:min(end, 24)] for ps in P]
"f/sigma of a companion at eight angles on each of four rings, one transit at a time, with the star's flux and along-scan place projected out."
const RR = (100.0, 200.0, 300.0, 500.0); const AA = 22.5:45:360
function fz(p, nm)
    w = whitening(p, [(0.0, 0.0, 1.0)], with(nm; tal=0.0)); r = white(w, p.y .- w.mu); T0 = p.E .* image(p, 0.0, 0.0); D0 = p.E .* (image(p, 1.0, 0.0) .- image(p, -1.0, 0.0)) ./ 2; X = white(w, [T0 D0]); F = qr(X); Q = Matrix(F.Q); r .-= Q * (Q' * r); bb = r
    map(RR) do R; Y = white(w, reduce(hcat, [p.E .* image(p, R * cosd(a), min(R, 600.0) * sind(a)) for a in AA])); Y .-= Q * (Q' * Y); mean(j -> min(dot(view(Y, :, j), bb)^2 / sum(abs2, view(Y, :, j)), 100.0), axes(Y, 2)), exp(mean(j -> log(sum(abs2, view(Y, :, j))), axes(Y, 2)) / 2); end
end
function zs(nm); map(oneinn) do ps; v = Vector{Any}(undef, length(ps)); Threads.@threads for i in eachindex(ps); v[i] = fz(ps[i], nm); end; [round(sqrt(median([x[j][1] for x in v]) ); digits=1) for j in 1:4], [round(-2.5log10(5 / exp(mean(log(x[j][2]) for x in v))); digits=1) for j in 1:4]; end; end
function rel(nm); s = score(nm); [(d = sort(first.(a) .- first.(b)); round(mean(d[1+length(d)÷20:end-length(d)÷20]); digits=1)) for (a, b) in zip(s, ref)], [round(median(last.(a)); digits=2) for a in s], zs(nm); end
show3(t) = "d ln evidence $(t[1])  chi2/n $(t[2])  f/sigma at 100, 200, 300, 500 mas (5 sigma dG, one transit): " * join([string(a[1], " (", join(a[2], " "), ")") for a in t[3]], "; ")
println("base ", base); println("   ", show3(rel(base)))
for kw in eval(Meta.parse(ARGS[3])); println(rpad(string(kw), 50), show3(rel(with(base; kw...)))); flush(stdout); end
