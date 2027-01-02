# Shape modes of library v3. One set per (field of view, CCD row) and AF strip, pooled over gates, with coefficients shared by the windows of a transit.
# Every window also has its own flux scale and shift, solved with the modes, so a mode holds no flux and no displacement.
const FG = EPSF.Grid(; half_al=1980.0, hx=15.0, half_ac=2700.0, hy=45.0)        # nodes of the spliced tables
const MG = EPSF.Grid(; half_al=570.0, hx=30.0, half_ac=1260.0, hy=90.0)         # nodes of the modes
smoothstep(t) = (t = clamp(t, 0.0, 1.0); t * t * (3 - 2t))
"Weight of the wide table at an offset: 0 inside 420 x 950 mas, 1 outside 510 x 1130."
wide_weight(w, z) = 1 - (1 - smoothstep((abs(w) - 420) / 90)) * (1 - smoothstep((abs(z) - 950) / 180))
"Table of a sample of `np` pixels from the one-pixel wide table, on the nodes of `g`."
function pixels(W, np, g)
    [sum(EPSF.interp(W, WG, clamp(g.x0 + (i - 1) * g.hx, -1949.0, 1919.0), clamp(g.y0 + (j - 1) * g.hy + (p - (np - 1) / 2) * PIXAC, -2609.0, 2519.0)) for p in 0:np-1) for i in 1:g.nx, j in 1:g.ny]
end
"The device's own table inside, the wide table outside."
function splice(core, gc, W, np; g=FG)
    out = [pixels(w, np, g) for w in W]
    for j in 1:g.ny, i in 1:g.nx
        w, z = g.x0 + (i - 1) * g.hx, g.y0 + (j - 1) * g.hy; f = wide_weight(w, z); f == 1 && continue
        for n in eachindex(out); out[n][i, j] = f * out[n][i, j] + (1 - f) * EPSF.interp(core[n], gc, w, z); end
    end
    return out
end
"All two-dimensional devices of a (field of view, row): name => [T1, T2] on FG."
function spliced_library(fov, row; core="$LIBDIR/v2", wide="$LIBDIR/v3")
    c = read_lib("$core/fov$(fov)_row$(row).h5"); w = read_lib("$wide/wide_fov$(fov)_row$(row).h5"); out = Dict{String,Vector{Matrix{Float64}}}(); lk = ReentrantLock()
    Threads.@threads for name in collect(keys(c))
        endswith(name, "_1d") && continue
        s = match(r"_af(\d)_", name)[1]; T, g = c[name]; r = splice(T, g, w["fov$(fov)_row$(row)_af$s"][1], s == "1" ? 2 : 1); lock(() -> out[name] = r, lk)
    end
    return out
end

"The windows `ks` against their devices' tables: residual and weight per sample (fractions of the star's light) and the three window directions (flux, along, across)."
struct Resid
    ks::Vector{Int}; dev::Vector{Int}; grp::Vector{Int}
    y::Array{Float32,3}; wt::Array{Float32,3}; D::Array{Float32,4}
end
function resid(win, ks, lib, strips; model=0.01, clip=10.0)
    n = length(ks); y = zeros(Float32, EPSF.NAC, EPSF.NAL, n); wt = zero(y); D = zeros(Float32, 3, EPSF.NAC, EPSF.NAL, n)
    tr = Dict(t => i for (i, t) in enumerate(unique(win.transit[ks])))
    Threads.@threads for q in 1:n
        k = ks[q]; T = lib[device(win, k)]; M, Mw, Mz = EPSF.window_model(T, FG, win, k); m = EPSF.sample_mask(win, k); E = win.electrons[k]
        # flux scale first, so that the residual is small
        a = 1.0
        for _ in 1:3
            sn = sd = 0.0
            for i in 1:win.n_al[k], j in 1:win.n_ac[k]
                m[j, i] || continue
                mu = a * E * M[j, i]; v = max(mu, 0) + win.background[k] + 25 + (model * mu)^2; sn += M[j, i] * E * (win.samples[j, i, k] - win.background[k]) / v; sd += (M[j, i] * E)^2 / v
            end
            sd > 0 && (a = sn / sd)
        end
        (0.7 < a < 1.3) || continue
        for i in 1:win.n_al[k], j in 1:win.n_ac[k]
            m[j, i] || continue
            mu = a * E * M[j, i]; v = max(mu, 0) + win.background[k] + 25 + (model * mu)^2; d = win.samples[j, i, k] - win.background[k] - mu
            abs(d) > clip * sqrt(v + (0.1 * mu)^2) && continue
            y[j, i, q] = d / (a * E); wt[j, i, q] = (a * E)^2 / v
            D[1, j, i, q] = M[j, i]; D[2, j, i, q] = Mw[j, i]; D[3, j, i, q] = Mz[j, i]
        end
    end
    return Resid(collect(ks), [findfirst(==(win.ccd[k]), strips) for k in ks], [tr[win.transit[k]] for k in ks], y, wt, D)
end
const NUIS = (1 / 0.05^2, 1 / 2.0^2, 1 / 10.0^2)          # prior precision of a window's flux scale and shifts [1, mas, mas]
"Values of the modes at every sample of the windows: [mode, ac, al, q]."
function mode_values(S, win, R)
    M = length(S[1]); u = zeros(Float32, M, EPSF.NAC, EPSF.NAL, length(R.ks))
    Threads.@threads for q in eachindex(R.ks)
        k = R.ks[q]
        for t in 1:M
            Ts = EPSF.smear_table(S[R.dev[q]][t], win.smear[k], MG.hy)
            for i in 0:win.n_al[k]-1, j in 0:win.n_ac[k]-1
                R.wt[j+1, i+1, q] > 0 || continue
                u[t, j+1, i+1, q] = EPSF.interp(Ts, MG, win.w0[k] + i * win.dw[k] + j * win.cw[k] - win.wstar[k], win.z0[k] + j * win.dz[k] + i * win.vz[k] - win.zstar[k])
            end
        end
    end
    return u
end
"""
Coefficients given the modes' values: c [transit, mode], the windows' flux and shifts e [3, q], and per transit ln-likelihood gain and the chi2
left. `prior` is the modes' precision matrix, `mean0` their prior mean per transit.
"""
function coefficients(u, R; prior=I, mean0=nothing)
    M = size(u, 1); G = maximum(R.grp); by = [Int[] for _ in 1:G]; for (q, g) in enumerate(R.grp); push!(by[g], q); end
    c = zeros(G, M); e = zeros(3, length(R.ks)); chi = zeros(G); ns = zeros(Int, G); logml = zeros(G); cov = zeros(M, M, G)
    Threads.@threads for g in 1:G
        m0 = mean0 === nothing ? zeros(M) : mean0[g, :]; P = Matrix{Float64}(prior * Matrix(I, M, M)); H = copy(P); r = P * m0; x = zeros(M + 3); st = []; yy = m0' * P * m0; ld = 0.0
        for q in by[g]
            A = zeros(M + 3, M + 3); b = zeros(M + 3)
            for i in 1:EPSF.NAL, j in 1:EPSF.NAC
                w = Float64(R.wt[j, i, q]); w > 0 || continue
                for t in 1:M; x[t] = u[t, j, i, q]; end; for t in 1:3; x[M+t] = R.D[t, j, i, q]; end
                y = Float64(R.y[j, i, q]); yy += w * y^2; ns[g] += 1
                for a in 1:M+3; b[a] += w * y * x[a]; for z in 1:a; A[a, z] += w * x[a] * x[z]; end; end
            end
            A = Matrix(Symmetric(A, :L)); N = A[M+1:end, M+1:end] + Diagonal(collect(NUIS)); B = A[1:M, M+1:end]; F = cholesky(Symmetric(N)); K = F \ B'
            H .+= A[1:M, 1:M] .- B * K; r .+= b[1:M] .- K' * b[M+1:end]; yy -= b[M+1:end]' * (F \ b[M+1:end]); ld += logdet(F) - sum(log, NUIS); push!(st, (q, F, B, b[M+1:end]))
        end
        F = cholesky(Symmetric(H)); cg = F \ r; c[g, :] = cg; cov[:, :, g] = inv(F)
        for (q, Fq, B, bq) in st; e[:, q] = Fq \ (bq - B' * cg); end
        chi[g] = yy - r' * cg; logml[g] = -(chi[g] + ld + logdet(F) - logdet(cholesky(Symmetric(P)))) / 2
    end
    return (; c, e, chi, ns, logml, cov)
end
"Modes given the coefficients, strip by strip."
function tables(c, e, win, R, D; smooth=1e-3)
    M = size(c, 2); g = MG; nn = EPSF.nnodes(g); S = Vector{Vector{Matrix{Float64}}}(undef, D)
    Threads.@threads :greedy for d in 1:D
        A = zeros(M * nn, M * nn); b = zeros(M * nn); idx, val = zeros(Int, 4096), zeros(4096)
        for q in findall(==(d), R.dev)
            k = R.ks[q]; offs, wk = EPSF.smear_kernel(win.smear[k], g.hy); cq = @view c[R.grp[q], :]
            for i in 0:win.n_al[k]-1, j in 0:win.n_ac[k]-1
                w = Float64(R.wt[j+1, i+1, q]); w > 0 || continue
                n = EPSF.window_rows!(idx, val, g, win, k, i, j, offs, wk); n == 0 && continue
                y = Float64(R.y[j+1, i+1, q]); for t in 1:3; y -= R.D[t, j+1, i+1, q] * e[t, q]; end
                @inbounds for t in 1:M
                    ot = (t - 1) * nn; f = w * cq[t]; for a in 1:n; b[ot+idx[a]] += f * y * val[a]; end
                    for s in 1:t
                        os = (s - 1) * nn; h = f * cq[s]
                        for bb in 1:n
                            hb = h * val[bb]; co = os + idx[bb]
                            @simd ivdep for a in 1:n; A[ot+idx[a], co] += hb * val[a]; end
                        end
                    end
                end
            end
        end
        for t in 1:M
            o = (t - 1) * nn; dd = sort!([A[o+i, o+i] for i in 1:nn if A[o+i, o+i] > 0]); isempty(dd) && (dd = [1.0]); st = dd[max(1, length(dd) ÷ 4)]
            for i in 1:nn; A[o+i, o+i] += 1e-3 * st + 1e-11 * dd[end]; end
            for j in 1:g.ny, i in 2:g.nx-1; cc = o + (j - 1) * g.nx + i; EPSF._add_penalty!(A, (cc - 1, cc, cc + 1), (1.0, -2.0, 1.0), smooth * st); end
            for j in 2:g.ny-1, i in 1:g.nx; cc = o + (j - 1) * g.nx + i; EPSF._add_penalty!(A, (cc - g.nx, cc, cc + g.nx), (1.0, -2.0, 1.0), smooth * st); end
        end
        th = cholesky!(Symmetric(A, :L)) \ b; S[d] = [reshape(th[(t-1)*nn+1:t*nn], g.nx, g.ny) for t in 1:M]
    end
    return S
end
"Rotate so that the coefficients are uncorrelated with unit variance about zero, largest first."
function rotate(S, c)
    F = svd(c ./ sqrt(size(c, 1))); R = F.V * Diagonal(F.S); M = size(c, 2)
    return [[sum(R[t, m] * S[d][t] for t in 1:M) for m in 1:M] for d in eachindex(S)], F.U .* sqrt(size(c, 1))
end
function fit_modes3(win, R, D, M; iterations=8, rng=Xoshiro(1), verbose=true)
    G = maximum(R.grp); c = randn(rng, G, M); e = zeros(3, length(R.ks)); S = nothing; h = Float64[]
    for it in 1:iterations
        t0 = time(); S = tables(c, e, win, R, D); t1 = time(); u = mode_values(S, win, R); f = coefficients(u, R; prior=1e-3I); c, e = f.c, f.e; S, c = rotate(S, c)
        push!(h, sum(f.chi) / sum(f.ns)); verbose && (@printf("  iteration %d: chi2 per sample %.3f (tables %.0f s, coefficients %.0f s)\n", it, h[end], t1 - t0, time() - t1); flush(stdout))
    end
    return S, c, h
end

# ---- the same least squares one mode at a time: with uncorrelated coefficients the modes' normal equations are nearly block diagonal ----
"Each strip's samples as sparse rows on the mode nodes: entries ptr[s]:ptr[s+1]-1 of (idx, val), sample s from window q."
struct Rows
    ptr::Vector{Int}; idx::Vector{Int32}; val::Vector{Float32}; q::Vector{Int32}; ji::Vector{NTuple{2,Int8}}
end
function sparse_rows(win, R, d)
    ptr = [1]; idx = Int32[]; val = Float32[]; qs = Int32[]; ji = NTuple{2,Int8}[]; ib, vb = zeros(Int, 4096), zeros(4096)
    for q in findall(==(d), R.dev)
        k = R.ks[q]; offs, wk = EPSF.smear_kernel(win.smear[k], MG.hy)
        for i in 0:win.n_al[k]-1, j in 0:win.n_ac[k]-1
            R.wt[j+1, i+1, q] > 0 || continue
            n = EPSF.window_rows!(ib, vb, MG, win, k, i, j, offs, wk); n == 0 && continue
            append!(idx, @view ib[1:n]); append!(val, @view vb[1:n]); push!(ptr, length(idx) + 1); push!(qs, q); push!(ji, (Int8(j + 1), Int8(i + 1)))
        end
    end
    return Rows(ptr, idx, val, qs, ji)
end
"One sweep over the modes of strip d; S is updated in place."
function sweep!(S, rows::Rows, c, e, R; smooth=1e-3)
    M = size(c, 2); g = MG; nn = EPSF.nnodes(g); ns = length(rows.q); r = zeros(ns); u = zeros(ns)
    dotrow(s, T) = (a = 0.0; @inbounds @simd for p in rows.ptr[s]:rows.ptr[s+1]-1; a += rows.val[p] * T[rows.idx[p]]; end; a)
    for s in 1:ns
        q = rows.q[s]; j, i = rows.ji[s]; y = Float64(R.y[j, i, q]); for t in 1:3; y -= R.D[t, j, i, q] * e[t, q]; end
        gq = R.grp[q]; for t in 1:M; y -= c[gq, t] * dotrow(s, S[t]); end; r[s] = y
    end
    A = zeros(nn, nn); b = zeros(nn)
    for t in 1:M
        fill!(A, 0); fill!(b, 0)
        @inbounds for s in 1:ns
            q = rows.q[s]; j, i = rows.ji[s]; ct = c[R.grp[q], t]; w = R.wt[j, i, q] * ct; u[s] = dotrow(s, S[t]); y = r[s] + ct * u[s]; a0, a1 = rows.ptr[s], rows.ptr[s+1] - 1
            for p in a0:a1
                h = w * ct * rows.val[p]; co = rows.idx[p]; b[co] += w * y * rows.val[p]
                @simd ivdep for o in p:a1; A[rows.idx[o], co] += h * rows.val[o]; end
            end
        end
        dd = sort!([A[i, i] for i in 1:nn if A[i, i] > 0]); isempty(dd) && continue; st = dd[max(1, length(dd) ÷ 4)]
        for i in 1:nn; A[i, i] += 1e-3 * st + 1e-11 * dd[end]; end
        for j in 1:g.ny, i in 2:g.nx-1; cc = (j - 1) * g.nx + i; EPSF._add_penalty!(A, (cc - 1, cc, cc + 1), (1.0, -2.0, 1.0), smooth * st); end
        for j in 2:g.ny-1, i in 1:g.nx; cc = (j - 1) * g.nx + i; EPSF._add_penalty!(A, (cc - g.nx, cc, cc + g.nx), (1.0, -2.0, 1.0), smooth * st); end
        new = cholesky!(Symmetric(A, :L)) \ b
        for s in 1:ns; r[s] -= c[R.grp[rows.q[s]], t] * (dotrow(s, new) - u[s]); end
        S[t] .= reshape(new, g.nx, g.ny)
    end
    return S
end
"`M` modes; `add` new ones are started from random coefficients on the residual of those already there, so a larger set can grow from a smaller."
function fit_modes_gs(win, R, D, M; iterations=12, rng=Xoshiro(1), verbose=true, start=nothing, tol=2e-3)
    G = maximum(R.grp); rows = Vector{Rows}(undef, D); Threads.@threads :greedy for d in 1:D; rows[d] = sparse_rows(win, R, d); end
    m0 = start === nothing ? 0 : size(start.c, 2); c = randn(rng, G, M); e = start === nothing ? zeros(3, length(R.ks)) : start.e; m0 > 0 && (c[:, 1:m0] = start.c)
    S = [[t <= m0 ? copy(start.S[d][t]) : zeros(MG.nx, MG.ny) for t in 1:M] for d in 1:D]; h = Float64[]
    for it in 1:iterations
        t0 = time(); Threads.@threads :greedy for d in 1:D; sweep!(S[d], rows[d], c, e, R); end; t1 = time()
        u = mode_values(S, win, R); f = coefficients(u, R; prior=1e-3I); e = f.e; S, c = rotate(S, f.c)
        push!(h, sum(f.chi) / sum(f.ns)); verbose && (@printf("  M %d iteration %d: chi2 per sample %.3f (tables %.0f s, coefficients %.0f s)\n", M, it, h[end], t1 - t0, time() - t1); flush(stdout))
        it > 2 && h[end-1] - h[end] < tol && break
    end
    return (; S, c, e, h)
end
