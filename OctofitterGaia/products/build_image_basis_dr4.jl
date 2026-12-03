# Assemble the instrument product of the DR4 image basis from the per-row
# library files that `raw-forward-model/psf/build_library.jl` fits to the
# epoch images of single stars.
#
# The library gives, per device, the image at effective wavenumber ν_ref and
# its change per `colour_unit` of DPAC's ν_eff (`nu_eff_used_in_astrometry`).
# The model's colour coordinate is the first G-band Legendre moment c₁ of the
# source's spectrum over `wavenumber_range`. Along the main sequence of the
# SED library, reddened by A₀ up to 1, and through the calibration stars'
# own relation between ν_eff and BP − RP (0.006 µm⁻¹ above Lindegren et al.
# 2021, Eq. 3),
#
#     ν_eff = NU0 + NU1 c₁      (rms 0.009 µm⁻¹, largest 0.023)
#
# so with x = (ν_eff − ν_ref) / colour_unit = A + B c₁ the product's terms
# are C₀ = T₁ + A T₂ and C₁ = B T₂, and a source's image is C₀ + c₁ C₁.
#
# Shape modes are stored as they are: a coefficient of one is one standard
# deviation over the transits of the calibration stars.
#
# Usage:
#   julia build_image_basis_dr4.jl <library directory> <out.h5> [number of modes]
#
# Output: one HDF5 file that `OctofitterGaia.ImageBasis` and `ImageInstrument`
# read; devices are named as `OctofitterGaia.dr4_device` names them.

using HDF5
include(joinpath(@__DIR__, "..", "src", "passbands.jl"))

const NU0, NU1 = 1.9699 + 0.0062, 1.1447

function main(dir, out, nmodes)
    ν_lo, ν_hi = wavenumber_range(gaia_passbands().G)
    files = sort(filter(f -> occursin(r"^fov\d_row\d\.h5$", f), readdir(dir)))
    isempty(files) && error("no fov<f>_row<r>.h5 in $dir")
    ndev = 0
    h5open(out, "w") do o
        a = attributes(o)
        a["instrument"] = "Gaia DR4 epoch images, empirical basis v1 (33 regions of the golden sample)"
        a["wavenumber_range"] = [ν_lo, ν_hi]
        a["degree"] = 1
        a["nu_eff_of_c1"] = [NU0, NU1]
        for file in files
            h5open(joinpath(dir, file), "r") do f
                ν_ref, unit = read(attributes(f)["nu_ref"]), read(attributes(f)["colour_unit"])
                A, B = (NU0 - ν_ref) / unit, NU1 / unit
                for dev in keys(f)
                    g = f[dev]
                    T, S = read(g["T"]), read(g["S"])                      # [term, i, j], [mode, i, j]
                    terms = similar(T)
                    terms[1, :, :] .= T[1, :, :] .+ Float32(A) .* T[2, :, :]
                    terms[2, :, :] .= Float32(B) .* T[2, :, :]
                    m = min(nmodes, size(S, 1))
                    d = create_group(o, dev)
                    d["x0"], d["hx"], d["y0"], d["hy"] = read(g["x0"]), read(g["hx"]), read(g["y0"]), read(g["hy"])
                    d["terms"] = terms
                    d["modes"] = reshape(S[1:m, :, :], m, 1, size(S, 2), size(S, 3))
                    for k in keys(attributes(g))
                        attributes(d)[k] = read(attributes(g)[k])
                    end
                    ndev += 1
                end
            end
        end
    end
    println("wrote ", out, ": ", ndev, " devices from ", length(files), " library files")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS[1], ARGS[2], length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 4)
end
