# One wide table per (field of view, CCD row): the fraction of a star's light in ONE PIXEL (59 x 177 mas) at an offset from it, before the
# across-scan smear of the exposure, pooled over AF strips and gates. Samples of 2 (AF1) or 12 (1-D) pixels are sums of it.
# The unknowns are ratios theta to a smooth positive template p, so sparse nodes fall back on the template and its neighbours.
const WG = EPSF.Grid(; half_al=1980.0, hx=30.0, half_ac=2700.0, hy=90.0)
const PIXAC = 176.8
npix(win, k) = win.n_ac[k] == 1 ? 12 : win.ccd[k] == 1 ? 2 : 1

"Across-scan node weights of sample j of window k: interpolation, smear, and the sum over the sample's pixels. Returns (first node, weights)."
function ac_weights(g, win, k, j)
    np = npix(win, k); z = win.z0[k] + j * win.dz[k] + 0.5 * (win.n_al[k] - 1) * win.vz[k] - win.zstar[k]
    offs, wk = EPSF.smear_kernel(win.smear[k], g.hy)
    lo = floor(Int, (z - (np - 1) / 2 * PIXAC - g.y0) / g.hy) + first(offs); hi = floor(Int, (z + (np - 1) / 2 * PIXAC - g.y0) / g.hy) + 3 + last(offs)
    v = zeros(hi - lo + 1)
    for p in 0:np-1
        uy = (z + (p - (np - 1) / 2) * PIXAC - g.y0) / g.hy; jy = floor(Int, uy); wy = EPSF.cubic_weights(uy - jy)
        for (o, w) in zip(offs, wk), q in 1:4
            v[jy+q-1+o-lo+1] += wy[q] * w
        end
    end
    return lo, v
end
"Model of every sample of window k (fraction of the star's light), NaN where a stencil leaves the table."
function wide_model(T, g, win, k)
    M = fill(NaN, EPSF.NAC, EPSF.NAL)
    for j in 0:win.n_ac[k]-1
        lo, v = ac_weights(g, win, k, j)
        (lo >= 1 && lo + length(v) - 1 <= g.ny) || continue
        for i in 0:win.n_al[k]-1
            ux = (win.w0[k] + i * win.dw[k] + j * win.cw[k] - win.wstar[k] - g.x0) / g.hx; ix = floor(Int, ux)
            (ix >= 1 && ix <= g.nx - 3) || continue
            wx = EPSF.cubic_weights(ux - ix); s = 0.0
            @inbounds for (b, vb) in enumerate(v), a in 1:4
                s += wx[a] * vb * T[ix+a-1, lo+b-1]
            end
            M[j+1, i+1] = s
        end
    end
    return M
end
const FRAC = 0.10                                # assumed fractional error of the wide table when weighting
"Smooth positive template on the nodes: medians of single-pixel samples in (|w|, |z|) cells, both signs together, then a log-space smoothing."
function template(win, ks, g)
    ew = [0; 30; 60; 100; 150; 220; 300; 400; 500; 620; 760; 920; 1100; 1300; 1550; 1850; 2200.0]; ez = [0; 90; 200; 330; 500; 700; 950; 1250; 1600; 2050; 2600; 3200.0]
    C = [Float64[] for _ in 1:length(ew)-1, _ in 1:length(ez)-1]
    for k in ks
        npix(win, k) == 1 || continue
        m = EPSF.sample_mask(win, k)
        for i in 1:win.n_al[k], j in 1:win.n_ac[k]
            m[j, i] || continue
            a = searchsortedlast(ew, abs(win.w0[k] + (i - 1) * win.dw[k])); b = searchsortedlast(ez, abs(win.z0[k] + (j - 1) * win.dz[k]))
            (a < length(ew) && b < length(ez)) && push!(C[a, b], (win.samples[j, i, k] - win.background[k]) / win.electrons[k])
        end
    end
    L = [length(c) > 30 ? log(max(median(c), 1e-7)) : NaN for c in C]
    for _ in 1:20, I in CartesianIndices(L)                       # empty cells from their neighbours
        isnan(L[I]) || continue
        nb = [L[J] for J in max(I - oneunit(I), CartesianIndex(1, 1)):min(I + oneunit(I), CartesianIndex(size(L))) if !isnan(L[J])]
        isempty(nb) || (L[I] = mean(nb))
    end
    cw = (ew[1:end-1] .+ ew[2:end]) ./ 2; cz = (ez[1:end-1] .+ ez[2:end]) ./ 2
    lin(c, x) = (x = clamp(x, c[1], c[end]); i = clamp(searchsortedlast(c, x), 1, length(c) - 1); (i, (x - c[i]) / (c[i+1] - c[i])))
    [begin
         (i, t), (j, u) = lin(cw, abs(g.x0 + (a - 1) * g.hx)), lin(cz, abs(g.y0 + (b - 1) * g.hy))
         exp((1 - t) * (1 - u) * L[i, j] + t * (1 - u) * L[i+1, j] + (1 - t) * u * L[i, j+1] + t * u * L[i+1, j+1])
     end for a in 1:g.nx, b in 1:g.ny], length.(C)
end
"Fit the wide table to the windows ks. Samples within `rmin` of the star are left out (the devices' own tables have them)."
function fit_wide(win, ks; g=WG, passes=3, clip=5.0, rmin=250.0, smooth=0.3, ridge=0.02, frac=FRAC, tmpl=nothing, colour_of=nothing)
    p = tmpl === nothing ? first(template(win, ks, g)) : max.(tmpl, 1e-8); nn = EPSF.nnodes(g); T = copy(p); th0 = colour_of === nothing ? 1.0 : 0.0; hits = zeros(g.nx, g.ny); stats = nothing
    for pass in 1:passes
        A, b = zeros(nn, nn), zeros(nn); fill!(hits, 0); idx, val = zeros(Int, 4000), zeros(4000); ns = 0; nc = 0; chi = 0.0
        for k in ks
            m = EPSF.sample_mask(win, k); x = EPSF.colour(win.nu[k]); M0 = colour_of === nothing ? nothing : wide_model(p, g, win, k); M = colour_of === nothing ? wide_model(T, g, win, k) : pass == 1 ? M0 : M0 .+ x .* wide_model(T, g, win, k); E = win.electrons[k]; rd2 = 25.0
            for j in 0:win.n_ac[k]-1
                lo, v = ac_weights(g, win, k, j); (lo >= 1 && lo + length(v) - 1 <= g.ny) || continue
                z = win.z0[k] + j * win.dz[k]
                for i in 0:win.n_al[k]-1
                    (m[j+1, i+1] && !isnan(M[j+1, i+1])) || continue
                    w = win.w0[k] + i * win.dw[k] + j * win.cw[k]; (npix(win, k) < 12 && hypot(w, z) < rmin) && continue
                    (npix(win, k) == 12 && abs(z) < 1300 && abs(w) < rmin) && continue
                    y = win.samples[j+1, i+1, k] - win.background[k]; mu = max(M[j+1, i+1], 0.0) * E
                    var = mu + win.background[k] + rd2 + (frac * mu)^2
                    d = (y - mu)^2 / var
                    (pass > 1 && d > clip^2) && (nc += 1; continue)
                    ns += 1; chi += d; wt = E^2 / var; t = y / E
                    M0 === nothing || (t = (t - M0[j+1, i+1]) * x; wt_ = wt * x^2)
                    ux = (w - g.x0) / g.hx; ix = floor(Int, ux); wx = EPSF.cubic_weights(ux - ix); n = 0
                    for (q, vb) in enumerate(v)
                        vb == 0 && continue
                        for a in 1:4
                            c = (lo + q - 2) * g.nx + ix + a - 1; n += 1; idx[n] = c; val[n] = wx[a] * vb * p[c]
                        end
                    end
                    @inbounds for a in 1:n
                        ia, va = idx[a], val[a] * (M0 === nothing ? wt : wt_)
                        b[ia] += val[a] * wt * t; hits[ia] += va * val[a]
                        for c in 1:a
                            A[ia, idx[c]] += va * val[c]          # idx ascends, so this is the lower triangle
                        end
                    end
                end
            end
        end
        # prior: theta = 1 +- 1/sqrt(ridge ...), smooth between neighbours; in absolute units (theta is a ratio), so weak where data are good
        for c in 1:nn
            A[c, c] += ridge * 100; b[c] += ridge * 100 * th0
        end
        lam = smooth * 100
        for j in 1:g.ny, i in 2:g.nx-1
            c = (j - 1) * g.nx + i; EPSF._add_penalty!(A, (c - 1, c, c + 1), (1.0, -2.0, 1.0), lam)
        end
        for j in 2:g.ny-1, i in 1:g.nx
            c = (j - 1) * g.nx + i; EPSF._add_penalty!(A, (c - g.nx, c, c + g.nx), (1.0, -2.0, 1.0), lam)
        end
        th = cholesky!(Symmetric(A, :L)) \ b
        T = reshape(th, g.nx, g.ny) .* p; stats = (; ns, clipped=nc / (ns + nc), chi2=chi / ns)
    end
    return (; T, template=p, hits, stats)
end
"Ratio data/model by cell of |w|, |z| for a subset of windows: (median ratio, robust scatter of the ratio, median photon part, n)."
function check_wide(T, g, win, ks; ew=[250, 450, 600, 800, 1100, 1500, 1950], ez=[0, 300, 800, 1400, 2600])
    C = [Tuple{Float64,Float64}[] for _ in 1:length(ew)-1, _ in 1:length(ez)-1]
    for k in ks
        m = EPSF.sample_mask(win, k); M = wide_model(T, g, win, k)
        for i in 1:win.n_al[k], j in 1:win.n_ac[k]
            (m[j, i] && !isnan(M[j, i]) && M[j, i] > 0) || continue
            a = searchsortedlast(ew, abs(win.w0[k] + (i - 1) * win.dw[k])); b = searchsortedlast(ez, abs(win.z0[k] + (j - 1) * win.dz[k]))
            (1 <= a < length(ew) && b < length(ez)) || continue
            mu = M[j, i] * win.electrons[k]
            push!(C[a, b], ((win.samples[j, i, k] - win.background[k]) / mu, sqrt(mu + win.background[k] + 25) / mu))
        end
    end
    [length(c) < 200 ? (NaN, NaN, NaN, length(c)) : (r = first.(c); md = median(r); (md, 1.4826 * median(abs.(r .- md)), median(last.(c)), length(c))) for c in C]
end
showcheck(R) = for r in eachrow(R)
    println(join([@sprintf("%5.2f ±%4.2f (%4.2f) %7d", x...) for x in r], " | "))
end
