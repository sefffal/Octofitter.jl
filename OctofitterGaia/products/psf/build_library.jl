# Build the image tables and shape modes of every device of one CCD row and field of view.
#
#   julia -t N build_library.jl <fov> <row> <out.h5> [calibration directory] [gates, e.g. 0,4,7]
#
# A device is (field of view, CCD row, AF strip, gate, window class). For each: a table
# at the reference colour and its change per 0.1 µm⁻¹ of effective wavenumber, fitted to
# calibration windows registered on the catalogue (EPSF.jl). Then, for the nine strips
# of a gate together, shape modes whose coefficients are shared by the windows of one
# field-of-view transit. Written per device as
#
#   <device>/T[n, i, j]        tables, n = 1 the image at ν_eff = EPSF.NU_REF, n = 2 its change per 0.1 µm⁻¹
#   <device>/S[m, i, j]        shape modes on the same nodes, unit coefficient = one standard deviation over transits
#   <device>/x0, hx, y0, hy    nodes [mas]
#   attributes                 windows used, residual levels before and after the modes, flux scatter
#
# with devices named fov<f>_row<r>_af<k>_g<gate> and …_g0_1d for one-dimensional windows.
#
# EPSF_NMODES=0 fits the tables only (no S): what GaiaTwin's twin uses, a quarter of the cost.

include(joinpath(@__DIR__, "EPSF.jl"))
using .EPSF, Statistics, LinearAlgebra, Printf, HDF5, Random

const NMODES = parse(Int, get(ENV, "EPSF_NMODES", "4"))
const MAXWIN = parse(Int, get(ENV, "EPSF_MAXWIN", "10000"))          # windows per device for the tables
const MAXTRANSITS = parse(Int, get(ENV, "EPSF_MAXTRANSITS", "1500"))  # transits per gate for the modes

"""
How the tables of a device are fitted (`TABLE_RULE`, written to every file). v1 (lib/v1, 2026-12-03): two passes, the
first weighted by the data, the second by the first pass's tables and with samples more than 6σ from them removed. The
first pass is biased low where the samples are bright (a 2 % model error weighted by the data favours the low samples),
so the second pass removed the cores of devices where the bias was largest: the weight that reached the core nodes fell
20–100× (e.g. fov1_row3_af2_g0, fov1_row2_af6_g0, fov1_row3_af9_g4), leaving them to the ridge and smoothness terms —
cores to −26 % of the peak, a dip and bump in AF9's gate-4 image (χ² per sample 99 against 7 for its neighbours), and
outer-node ringing. v2 (P6, 2026-12-10, `psf/exp/17_defects.jl`): three passes; the second is weighted by the first's
tables without the clip, the third by the second's with the 6σ clip. On those devices χ² per sample 7.6, 5.7 and 9.1
(v1: 16.1, 7.4, 99), cores positive; healthy devices are unchanged (fov1_row3_af5_g0: 5.7 either way).
"""
const TABLE_RULE = "epsf_tables_v2: 3 passes, 6-sigma sample clip only in the third (v1: 2 passes, clip in the second)"
const NPASS, CLIP_PASS = 3, 3

fine_grid(oned) = oned ? EPSF.Grid(; half_al=630.0, hx=15.0, half_ac=885.0, hy=177.0) : EPSF.Grid()
mode_grid(oned) = oned ? EPSF.Grid(; half_al=450.0, hx=30.0, half_ac=1062.0, hy=354.0) : EPSF.Grid(; half_al=450.0, hx=30.0, half_ac=900.0, hy=90.0)

"Tables of one device from its windows `ks`; returns (tables, amp, good, stats)."
function fit_device(g, win, ks; rng)
    length(ks) > MAXWIN && (ks = sort(shuffle(rng, ks)[1:MAXWIN]))
    amp = Dict(k => 1.0 for k in ks)
    ampv = ones(length(win))
    good = copy(ks)
    tables = nothing
    chi = Float64[]
    for it in 1:NPASS
        fit = EPSF.Fit(g, 2)
        EPSF.accumulate!(fit, win, good, ampv; tables, clip=it == CLIP_PASS ? 6.0 : Inf)
        tables = EPSF.solve(fit)
        r = [EPSF.fit_window(tables, g, win, k) for k in ks]
        a = [x.amp for x in r]
        chi = [x.chi2 / max(x.n, 1) for x in r]
        ok = (chi .< 5 * median(chi)) .& (abs.(a ./ median(a) .- 1) .< 0.15) .& isfinite.(a)
        s = median(a[ok])
        tables = [T .* s for T in tables]
        for (q, k) in enumerate(ks)
            ampv[k] = a[q] / s
        end
        good = ks[ok]
    end
    a = [ampv[k] for k in good]
    stats = (; nwin=length(good), nstars=length(unique(win.star[good])), chi2=median(chi), amp_scatter=1.4826 * median(abs.(a .- 1)))
    return tables, ampv, good, stats
end

"A table on `gm` resampled on the nodes of `g` (zero beyond it)."
resample(S, gm, g) = [EPSF.interp(S, gm, g.x0 + (i - 1) * g.hx, g.y0 + (j - 1) * g.hy) for i in 1:g.nx, j in 1:g.ny]

function main(fov, row, out, dir, gates)
    files = filter(endswith(".h5"), readdir(dir; join=true))
    t0 = time()
    win = EPSF.load_windows(files; verbose=false, select=(col, scol, star) -> (col("fov") .== fov) .& (col("row") .== row) .&
        (scol("ruwe")[star] .< 1.25) .& (scol("ipd_frac_multi_peak")[star] .<= 2))
    oned = win.n_ac .== 1
    win.smear[oned] .= 0.0                      # a sample of twelve pixels across scan holds the smeared image whole
    @printf("fov %d row %d: %d windows loaded (%.0f s)\n", fov, row, length(win), time() - t0); flush(stdout)
    rng = Random.Xoshiro(100 * fov + row)
    h5open(out, "w") do f
        attributes(f)["nu_ref"] = EPSF.NU_REF
        attributes(f)["colour_unit"] = 0.1
        attributes(f)["saturation"] = EPSF.SATURATION[]
        attributes(f)["table_rule"] = TABLE_RULE
        attributes(f)["nmodes"] = NMODES
        # every device of the row in one pool (the ungated devices cost ten times the gated ones), then per gate the modes
        classes = [(gate, cls) for gate in gates for cls in (:d2, :d1) if !(cls == :d1 && gate != 0)]   # a faint star under a brighter one's gate: under 1 % of 1-D windows, left out
        tasks = Tuple{Int,Int,Vector{Int}}[]                     # (class index, strip, windows)
        for (ci, (gate, cls)) in enumerate(classes)
            sel = findall((win.gate .== gate) .& (oned .== (cls == :d1)))
            for s in sort(unique(win.ccd[sel]))
                push!(tasks, (ci, s, [k for k in sel if win.ccd[k] == s]))
            end
        end
        seeds = [Random.Xoshiro(rand(rng, UInt64)) for _ in tasks]
        cost = [length(t[3]) * (classes[t[1]][2] == :d1 ? 1 : EPSF.gate_lines(classes[t[1]][1])) for t in tasks]
        order = sortperm(cost; rev=true)
        done = Vector{Any}(undef, length(tasks))
        Threads.@threads :greedy for q in order
            done[q] = length(tasks[q][3]) < 300 ? nothing : fit_device(classes[tasks[q][1]][2] == :d1 ? fine_grid(true) : fine_grid(false), win, tasks[q][3]; rng=seeds[q])
        end
        @printf("fov %d row %d: %d device tables (%.0f s)\n", fov, row, count(!isnothing, done), time() - t0); flush(stdout)
        for (ci, (gate, cls)) in enumerate(classes)
            is1 = cls == :d1
            mine = [q for q in eachindex(tasks) if tasks[q][1] == ci]
            isempty(mine) && continue
            strips = [tasks[q][2] for q in mine]
            g, gm = fine_grid(is1), mode_grid(is1)
            results = [done[q] for q in mine]
            have = [si for si in eachindex(strips) if results[si] !== nothing]
            isempty(have) && continue
            if NMODES == 0
                for si in have
                    tables, _, good, st = results[si]
                    name = string("fov", fov, "_row", row, "_af", strips[si], "_g", gate, is1 ? "_1d" : "")
                    grpf = create_group(f, name)
                    grpf["x0"], grpf["hx"], grpf["y0"], grpf["hy"] = g.x0, g.hx, g.y0, g.hy
                    grpf["T"] = Float32.(permutedims(cat(tables...; dims=3), (3, 1, 2)))
                    a = attributes(grpf)
                    a["windows"], a["stars"], a["chi2_per_sample"], a["flux_scatter"] = st.nwin, st.nstars, st.chi2, st.amp_scatter
                    a["gmag_range"] = collect(quantile(win.gmag[good], [0.02, 0.5, 0.98]))
                    a["flux_in_table"] = sum(tables[1]) * g.hx * g.hy / (median(win.dw[good]) * (is1 ? g.hy : median(win.dz[good])))
                end
                continue
            end
            # shape modes over the strips together, a coefficient set per transit
            devof = Dict(strips[si] => d for (d, si) in enumerate(have))
            pool = reduce(vcat, [results[si][3] for si in have])
            transits = unique(win.transit[pool])
            length(transits) > MAXTRANSITS && (transits = shuffle(rng, transits)[1:MAXTRANSITS])
            tid = Dict(t => i for (i, t) in enumerate(transits))
            ks = [k for k in pool if haskey(tid, win.transit[k])]
            dev = [devof[win.ccd[k]] for k in ks]
            grp = [tid[win.transit[k]] for k in ks]
            # all strips share one flux-scale vector: windows are disjoint between devices
            ampv = ones(length(win))
            for si in have, k in results[si][3]
                ampv[k] = results[si][2][k]
            end
            tabs = [results[si][1] for si in have]
            ρ, wt = EPSF.residuals(k -> tabs[devof[win.ccd[k]]], g, win, ks, ampv)
            base = sum(wt .* ρ .^ 2) / max(count(>(0), wt), 1)
            S, c, hist = EPSF.fit_modes(gm, win, ks, dev, grp, ρ, wt, NMODES; iterations=5, verbose=false, ndev=length(have))
            cors = [(n, [cor(c[grp, m], v) for m in 1:NMODES]) for (n, v) in (("year", win.year[ks]), ("mu", win.mu[ks]), ("nu", win.nu[ks]), ("gmag", win.gmag[ks]))]
            @printf("gate %2d %s: %d strips, %d transits for the modes; residual² per sample %.2f → %.2f; |corr| of modes with year %s, AC pixel %s (%.0f s)\n",
                gate, is1 ? "1-D" : "2-D", length(have), length(transits), base, hist[end],
                join(round.(abs.(cors[1][2]); digits=2), "/"), join(round.(abs.(cors[2][2]); digits=2), "/"), time() - t0)
            flush(stdout)
            for (d, si) in enumerate(have)
                tables, _, good, st = results[si]
                name = string("fov", fov, "_row", row, "_af", strips[si], "_g", gate, is1 ? "_1d" : "")
                grpf = create_group(f, name)
                grpf["x0"], grpf["hx"], grpf["y0"], grpf["hy"] = g.x0, g.hx, g.y0, g.hy
                grpf["T"] = Float32.(permutedims(cat(tables...; dims=3), (3, 1, 2)))
                grpf["S"] = Float32.(permutedims(cat([resample(S[d][m], gm, g) for m in 1:NMODES]...; dims=3), (3, 1, 2)))
                a = attributes(grpf)
                a["windows"], a["stars"], a["chi2_per_sample"], a["flux_scatter"] = st.nwin, st.nstars, st.chi2, st.amp_scatter
                a["gmag_range"] = collect(quantile(win.gmag[good], [0.02, 0.5, 0.98]))
                a["modes_residual2_before"], a["modes_residual2_after"] = base, hist[end]
                a["flux_in_table"] = sum(tables[1]) * g.hx * g.hy / (median(win.dw[good]) * (is1 ? g.hy : median(win.dz[good])))
                for (n, v) in cors
                    a["mode_corr_" * n] = v
                end
            end
        end
    end
    @printf("fov %d row %d done (%.0f s)\n", fov, row, time() - t0)
end

if abspath(PROGRAM_FILE) == @__FILE__
    fov, row = parse(Int, ARGS[1]), parse(Int, ARGS[2])
    dir = length(ARGS) >= 4 ? ARGS[4] : joinpath(@__DIR__, "win", "cal33")
    gates = length(ARGS) >= 5 ? parse.(Int, split(ARGS[5], ",")) : [0, 4, 7, 8, 9, 10, 11, 12]
    BLAS.set_num_threads(1)
    main(fov, row, ARGS[3], dir, gates)
end
