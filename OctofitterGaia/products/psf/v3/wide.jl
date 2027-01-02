# The wide part of the PSF library: windows at any offset from bright stars (extract_wide.py), as EPSF.Windows.
using HDF5, LinearAlgebra, Statistics, Printf, Random
const WINDIR = get(ENV, "PSF_WINDIR", joinpath(@__DIR__, "..", "win"))      # extracted windows
const LIBDIR = get(ENV, "PSF_LIBDIR", joinpath(@__DIR__, "..", "lib"))      # library files
nu_of_bprp(x) = 1.766 - 1.61 / pi * atan(0.531 * x)           # Lindegren et al. 2021 Eq. 3, with the calibration stars' +0.006

"Windows of extract_wide.py's file as `EPSF.Windows` (the star at w = z = 0) and, beside them, whether each is the star's own."
function load_wide(file; select=(c, s) -> trues(length(c("star"))))
    h5open(file) do f
        c(n) = read(f["win/" * n]); s(n) = read(f["stars/" * n])
        st = Int.(c("star")) .+ 1
        bp = s("bp_rp"); G = s("G"); rate = s("rate"); sid = s("source_id")
        ok = select(c, s) .& isfinite.(bp[st])
        ix = findall(ok); n = length(ix)
        gate = Int8.(c("gate")[ix]); lines = Int32.(EPSF.gate_lines.(gate)); ex = lines .* EPSF.TDI_PERIOD
        nac = Int8.(c("n_ac")[ix]); ccd = Int8.(c("ccd")[ix]); pix = [nac[i] == 1 ? 12 : ccd[i] == 1 ? 2 : 1 for i in 1:n]
        smp = f["samples"][:, :, :][:, :, ix]
        vz = c("vz")[ix]; r = rate[st[ix]]
        w = EPSF.Windows(smp, Int8.(c("n_al")[ix]), nac, Int32.(st[ix]), fill(Int16(1), n), c("transit")[ix], Int8.(c("fov")[ix]), Int8.(c("row")[ix]), ccd, gate, lines, ex,
            c("w0")[ix], c("z0")[ix], c("dw")[ix], c("dz")[ix], c("cw")[ix], vz, zeros(n), zeros(n), vz .* lines, r .* ex,
            Float64.(c("bg")[ix]) .* pix .* ex, Float64.(c("bgerr")[ix]) .* pix .* ex, nu_of_bprp.(bp[st[ix]]), G[st[ix]], c("year")[ix], Float64.(c("mu")[ix]),
            zeros(n), zeros(Int32, n), zeros(Int32, n), zeros(n), zeros(n), zeros(n), [basename(file)], Dict{String,Vector}("source_id" => sid))
        return w, c("own")[ix] .!= 0
    end
end

"Device tables of a library file: name => (T::Vector{Matrix}, Grid)."
function read_lib(file)
    h5open(file) do f
        Dict(k => (g = f[k]; T = Float64.(read(g["T"])); ([T[n, :, :] for n in axes(T, 1)], EPSF.Grid(read(g["x0"]), read(g["hx"]), size(T, 2), read(g["y0"]), read(g["hy"]), size(T, 3)))) for k in keys(f))
    end
end
device(win, k) = string("fov", win.fov[k], "_row", win.row[k], "_af", win.ccd[k], "_g", win.gate[k], win.n_ac[k] == 1 ? "_1d" : "")
