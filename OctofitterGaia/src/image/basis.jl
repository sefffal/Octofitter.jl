# ---------------------------------------------------
# Image block, part 1: the chromatic image basis
#
# The image of a point source in an AF window is linear in its spectrum, so
# it is a sum over a small basis,
#
#     image(Δw, Δz) = Σ_n c_n C_n(Δw, Δz),      c_n = ⟨P_n(ν)⟩
#
# with c_n the photon-weighted Legendre moments of wavenumber over the
# source's spectrum in the G band (`chromatic_moments!`) and C_n fixed
# functions of the offset from the source: the instrument. C_n already
# includes the integration over the sample and the smearing of TDI, so the
# model evaluates it at sample centres. A blend is the sum of its
# components' images, each with its own moments, which a single colour per
# source cannot express.
#
# The C_n are a calibration product, one set per device (field of view, CCD,
# gate, window class). Until DR4 they come from GaiaTwin's wavefront optics
# (`products/build_image_basis_gaiatwin.jl`).
# ---------------------------------------------------

"""
    ImageBasis(path, device)

The chromatic image basis of one device, read from an instrument product.
`terms[n, i, j]` is `C_{n-1}` at along-scan offset `x0 + (i - 1) hx` and
across-scan offset `y0 + (j - 1) hy` [mas] from the source: the fraction of
the light in a sample centred there, for the n-th Legendre moment of the
spectrum. Between nodes it is interpolated bicubically (Catmull–Rom),
continuous with continuous first derivatives; beyond the table it is zero.

`wavenumber_range` [µm⁻¹] is the range the Legendre polynomials are mapped
over; it must be that of the [`SEDFunctionals`](@ref) the moments come from.

`modes[m, n, i, j]` are the device's shape modes, on the same nodes: the
directions in which its calibration is uncertain, each a perturbation of
the first `size(modes, 2)` chromatic terms (the higher ones are left
alone), scaled so that a coefficient of one is one standard deviation of
the calibration's scatter. There may be none.
"""
struct ImageBasis
    name::String
    x0::Float64
    hx::Float64
    y0::Float64
    hy::Float64
    terms::Array{Float32,3}
    modes::Array{Float32,4}
    wavenumber_range::Tuple{Float64,Float64}
    function ImageBasis(name, x0, hx, y0, hy, terms::Array{Float32,3}, modes::Array{Float32,4}, wavenumber_range)
        size(modes)[3:4] == size(terms)[2:3] || throw(DimensionMismatch("shape modes and chromatic terms are on different nodes"))
        1 <= size(modes, 2) <= size(terms, 1) || throw(DimensionMismatch("shape modes have $(size(modes, 2)) chromatic terms, the basis $(size(terms, 1))"))
        return new(name, x0, hx, y0, hy, terms, modes, wavenumber_range)
    end
end
ImageBasis(name, x0, hx, y0, hy, terms::Array{Float32,3}, wavenumber_range) =
    ImageBasis(name, x0, hx, y0, hy, terms, zeros(Float32, 0, 1, size(terms, 2), size(terms, 3)), wavenumber_range)

function ImageBasis(path::AbstractString, device::AbstractString)
    h5open(path, "r") do f
        haskey(f, device) || throw(ArgumentError("no device \"$device\" in $path; it has $(join(keys(f), ", "))"))
        g = f[device]
        ν = read(attributes(f)["wavenumber_range"])
        terms = read(g["terms"])
        name = string(read(attributes(f)["instrument"]), ", ", device)
        haskey(g, "modes") || return ImageBasis(name, read(g["x0"]), read(g["hx"]), read(g["y0"]), read(g["hy"]), terms, (ν[1], ν[2]))
        ImageBasis(name, read(g["x0"]), read(g["hx"]), read(g["y0"]), read(g["hy"]), terms, read(g["modes"]), (ν[1], ν[2]))
    end
end

"Number of basis terms: the degree of the chromatic expansion plus one."
nterms(b::ImageBasis) = size(b.terms, 1)

"Number of shape modes of the device."
nshapes(b::ImageBasis) = size(b.modes, 1)

function Base.show(io::IO, b::ImageBasis)
    print(io, "ImageBasis(", b.name, "; ", nterms(b), " terms, ", nshapes(b), " shape modes, ±", round(Int, -b.x0), " × ±", round(Int, -b.y0),
        " mas at ", b.hx, " × ", b.hy, " mas)")
end

# Catmull–Rom weights along one uniform axis and the array index of the first
# of the four nodes they apply to; `nothing` when the four are not all inside
# the table.
@inline function _axis_stencil(x, x0, h, n)
    u = (x - x0) / h
    i = floor(Int, u)
    (i >= 1 && i <= n - 3) || return nothing
    return i, _cubic_weights(u - i)
end

# ---------------------------------------------------
# Across-scan motion smear
# ---------------------------------------------------
#
# During an exposure the image drifts across scan while the charge is clocked
# along scan only, so the image a window records is the device's image
# averaged over a boxcar of the drift's length along z. The drift is the
# across-scan motion per TDI line times the lines of the gate: nothing for the
# shortest gates, more than four pixels without a gate. The average of a
# Catmull–Rom interpolant over a boxcar is a fixed linear combination of its
# nodes, so a smeared device is another table on the same nodes.

# Antiderivative from 0 of the Catmull–Rom cardinal kernel (support ±2, integral 1).
function _cubic_kernel_integral(t)
    s, a = sign(t), abs(t)
    a >= 2 && return 0.5s
    a <= 1 && return s * (0.375a^4 - (2.5 / 3) * a^3 + a)
    F(u) = -0.125u^4 + (2.5 / 3) * u^3 - 2u^2 + 2u
    return s * (13 / 24 + F(a) - F(1.0))
end

"""
    smear_weights(L, h) -> (offsets, weights)

Node `j` of the table of a Catmull–Rom interpolant of step `h` averaged over
a boxcar of length `|L|` is `Σ_m weights[m] T[j + offsets[m]]`. The weights
sum to one.
"""
function smear_weights(L::Real, h::Real)
    ℓ = abs(L) / h
    ℓ < 1e-6 && return [0], [1.0]
    M = ceil(Int, ℓ / 2 + 2)
    offsets = collect(-M:M)
    weights = [(_cubic_kernel_integral(m + ℓ / 2) - _cubic_kernel_integral(m - ℓ / 2)) / ℓ for m in offsets]
    keep = findall(w -> abs(w) > 1e-14, weights)
    return offsets[keep], weights[keep]
end

function _smear_last(A::AbstractArray, offsets, weights)
    S = zeros(eltype(A), size(A))
    d, ny = ndims(A), size(A, ndims(A))
    for (o, w) in zip(offsets, weights), j in 1:ny
        1 <= j + o <= ny || continue
        selectdim(S, d, j) .+= eltype(A)(w) .* selectdim(A, d, j + o)
    end
    return S
end

"""
    smeared(basis, L) -> ImageBasis

The image basis of the same device for an exposure during which the image
drifts across scan by `L` [mas]: chromatic terms and shape modes averaged
over a boxcar of length `|L|` along z. `L = 0` returns `basis` itself.
"""
function smeared(b::ImageBasis, L::Real)
    offsets, weights = smear_weights(L, b.hy)
    length(offsets) == 1 && return b
    return ImageBasis(string(b.name, ", smeared ", round(abs(L); digits=1), " mas"), b.x0, b.hx, b.y0, b.hy,
        _smear_last(b.terms, offsets, weights), _smear_last(b.modes, offsets, weights), b.wavenumber_range)
end

"""
    image_terms!(out, basis, Δw, Δz) -> out

Fill `out[n]` with `C_{n-1}` at the offset (`Δw`, `Δz`) [mas] of a sample
centre from the source, along and across scan. Zeros beyond the table.
"""
function image_terms!(out::AbstractVector, b::ImageBasis, Δw, Δz)
    fill!(out, 0)
    sx = _axis_stencil(Δw, b.x0, b.hx, size(b.terms, 2))
    sy = _axis_stencil(Δz, b.y0, b.hy, size(b.terms, 3))
    (sx === nothing || sy === nothing) && return out
    (i, wx), (j, wy) = sx, sy
    C = b.terms
    @inbounds for q in 1:4, p in 1:4
        w = wx[p] * wy[q]
        for n in eachindex(out)
            out[n] += w * C[n, i+p-1, j+q-1]
        end
    end
    return out
end

"""
    image_fraction(basis, moments, Δw, Δz)

Fraction of a source's G-band photons in a sample centred (`Δw`, `Δz`) [mas]
from it, for a source whose chromatic moments ⟨P_n(ν)⟩, n = 1…degree, are
`moments` (the zeroth is one; see [`chromatic_moments!`](@ref)).
"""
function image_fraction(b::ImageBasis, moments::AbstractVector, Δw, Δz)
    length(moments) == nterms(b) - 1 ||
        throw(DimensionMismatch("$(length(moments)) moments for a basis of degree $(nterms(b) - 1)"))
    T = promote_type(eltype(moments), typeof(Δw), typeof(Δz), Float64)
    sx = _axis_stencil(Δw, b.x0, b.hx, size(b.terms, 2))
    sy = _axis_stencil(Δz, b.y0, b.hy, size(b.terms, 3))
    (sx === nothing || sy === nothing) && return zero(T)
    (i, wx), (j, wy) = sx, sy
    C = b.terms
    acc = zero(T)
    @inbounds for q in 1:4, p in 1:4
        c = T(C[1, i+p-1, j+q-1])
        for n in eachindex(moments)
            c += moments[n] * C[n+1, i+p-1, j+q-1]
        end
        acc += wx[p] * wy[q] * c
    end
    return acc
end

# One source at one sample: ((f, ∂f/∂Δw, ∂f/∂Δz), shapes), with `f` the
# fraction of the source's light in a sample whose centre is (Δw, Δz) from
# it and `shapes[m]` the change of that fraction per unit of shape mode m.
# `cvec` is (1, moments...). Everything stays in registers: the numbers of
# chromatic terms, of modes and of the modes' chromatic terms are type
# parameters.
@inline function _point(b::ImageBasis, cvec::NTuple{NT,Tc}, Δw, Δz, ::Val{M}, ::Val{NM}) where {NT,Tc,M,NM}
    T = promote_type(Tc, typeof(Δw), typeof(Δz), Float64)
    ux, uy = (Δw - b.x0) / b.hx, (Δz - b.y0) / b.hy
    f = fw = fz = zero(T)
    shapes = ntuple(_ -> zero(T), Val(M))
    _in_table(b, ux, uy) || return (f, fw, fz), shapes
    i, j = floor(Int, ux), floor(Int, uy)
    wx, wy = _cubic_weights(ux - i), _cubic_weights(uy - j)
    dx, dy = _cubic_dweights(ux - i), _cubic_dweights(uy - j)
    C, S = b.terms, b.modes
    @inbounds for q in 1:4
        jq = j + q - 1
        r0 = r1 = zero(T)
        rs = ntuple(_ -> zero(T), Val(M))
        for p in 1:4
            ip = i + p - 1
            c = zero(Tc)
            @simd for n in 1:NT
                c += cvec[n] * C[n, ip, jq]
            end
            r0 += wx[p] * c
            r1 += dx[p] * c
            rs = rs .+ wx[p] .* _mode_nodes(S, cvec, ip, jq, Val(M), Val(NM))
        end
        f += wy[q] * r0
        fw += wy[q] * r1
        fz += dy[q] * r0
        shapes = shapes .+ wy[q] .* rs
    end
    return (f, fw / b.hx, fz / b.hy), shapes
end

# Whether the four-by-four stencil about table coordinates (ux, uy) is inside the table; false for NaN.
@inline _in_table(b::ImageBasis, ux, uy) = (ux >= 1) & (ux < size(b.terms, 2) - 2) & (uy >= 1) & (uy < size(b.terms, 3) - 2)

# The chromatic sum of every shape mode at one node of the table.
@inline _mode_nodes(S::Array{Float32,4}, cvec::NTuple, ip, jq, ::Val{M}, ::Val{NM}) where {M,NM} =
    ntuple(m -> _mode_node(S, cvec, m, ip, jq, Val(NM)), Val(M))
@inline _mode_node(S::Array{Float32,4}, cvec::NTuple, m, ip, jq, ::Val{NM}) where {NM} =
    +(ntuple(n -> @inbounds(cvec[n] * S[m, n, ip, jq]), Val(NM))...)

# (1, moments...) as a tuple of `NT` numbers.
@inline _cvec(moments::AbstractVector, ::Val{NT}) where {NT} =
    ntuple(n -> n == 1 ? one(eltype(moments)) : @inbounds(moments[n-1]), Val(NT))

"""
    image_point!(out, basis, moments, Δw, Δz) -> out

Everything the likelihood needs of one source at one sample, whose centre is
(`Δw`, `Δz`) [mas] from the source: `out[1]` the fraction of the source's
light in the sample ([`image_fraction`](@ref)), `out[2]` and `out[3]` its
derivatives with respect to `Δw` and `Δz` [mas⁻¹], and `out[3 + m]` the
change of the fraction per unit coefficient of shape mode `m`, for as many
modes as `out` has room for. Zeros beyond the table.
"""
function image_point!(out::AbstractVector, b::ImageBasis, moments::AbstractVector, Δw, Δz)
    M = length(out) - 3
    0 <= M <= nshapes(b) || throw(DimensionMismatch("$M shape modes asked of a basis with $(nshapes(b))"))
    length(moments) == nterms(b) - 1 ||
        throw(DimensionMismatch("$(length(moments)) moments for a basis of degree $(nterms(b) - 1)"))
    return _image_point!(out, b, moments, Δw, Δz, Val(M), Val(size(b.modes, 2)), Val(nterms(b)))
end
function _image_point!(out, b, moments, Δw, Δz, ::Val{M}, ::Val{NM}, ::Val{NT}) where {M,NM,NT}
    (f, fw, fz), shapes = _point(b, _cvec(moments, Val(NT)), Δw, Δz, Val(M), Val(NM))
    @inbounds out[1], out[2], out[3] = f, fw, fz
    for m in 1:M
        @inbounds out[3+m] = shapes[m]
    end
    return out
end

"""
    window_mean!(μ, basis, w, z, background, sources) -> μ

Expected electrons in the samples of one window: `μ[k]` for the sample whose
centre is at (`w[k]`, `z[k]`) [mas], the window's along- and across-scan
coordinates. `sources` is a tuple with one `(; w, z, electrons, moments)`
per point of the scene: its position in the same coordinates, the electrons
it delivers in the exposure, and its chromatic moments. `background` is in
electrons per sample.
"""
function window_mean!(μ::AbstractArray, b::ImageBasis, w::AbstractArray, z::AbstractArray, background, sources::Tuple)
    size(μ) == size(w) == size(z) || throw(DimensionMismatch("μ, w and z must have the same size"))
    fill!(μ, background)
    for s in sources
        @inbounds for k in eachindex(μ, w, z)
            μ[k] += s.electrons * image_fraction(b, s.moments, w[k] - s.w, z[k] - s.z)
        end
    end
    return μ
end
