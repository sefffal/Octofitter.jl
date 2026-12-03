# ---------------------------------------------------
# Image block, part 4: DR4's epoch_image table
#
# The released table (one row per field-of-view transit, nine AF windows as
# nested lists) is cut per source by `raw-forward-model/psf/extract/
# extract_windows.py` into an HDF5 file with one row per window, joined with
# the epoch astrometry's per-CCD times. This file turns that into the table
# `EpochImages` reads, and holds the facts about the released data that the
# documentation leaves out and the data settled (see the PSF library notes):
#
#   - the gate table and TDI period: with them the windows' electrons agree
#     with the CCD photometry's `af_flux` to 1–2 % in every gate;
#   - the detector is linear to 200 ke⁻ per sample and falls 5–9 % above;
#   - transits AGIS did not use include those before its time span
#     (September 2014), whose sample positions are wrong along scan by
#     4.7 pixels per CCD strip from AF5;
#   - sample (i, j), zero-based, is at w = w₀ + iΔw + j c_w,
#     z = z₀ + jΔz + i v_z, with v_z the across-scan motion per TDI line.
# ---------------------------------------------------

"Seconds per TDI line."
const DR4_TDI_PERIOD = 982.8e-6

"TDI lines integrated with gate `g` (0: no gate)."
dr4_gate_lines(g::Integer) = g == 0 ? 4500 : g == 12 ? 2900 : 1 <= g <= 11 ? 2^g : throw(ArgumentError("no gate $g"))

"Electrons per sample at and above which a sample, and its neighbours within two lines in the same column, are not used."
const DR4_SATURATION = 1.8e5

"MJD (TCB) before which no transit is used by AGIS and the published sample positions of `epoch_image` are not valid."
const DR4_AGIS_START = 56941.12

"Name of the image basis of a window: field of view, CCD row, AF strip, gate, and `_1d` for one-dimensional windows."
dr4_device(fov, row, strip, gate, oned::Bool) = string("fov", fov, "_row", row, "_af", strip, "_g", gate, oned ? "_1d" : "")

"""
    dr4_epoch_images(path, source_id; devices = nothing, saturation = DR4_SATURATION, agis_only = false,
                     floor_fraction = 0.0)
        -> (; table, source, tangent_point, dropped)

The epoch images of one source from an extractor file, as the table
[`EpochImages`](@ref) reads: one row per AF window, the rows of a transit
adjacent and in time order, electrons with saturated samples and their
column neighbours set to `NaN`, the background in electrons per sample, the
across-scan smear of each exposure, and the device name.

Windows are left out when they have no geometry or epoch astrometry, a gate
that is not single and clean, a flag for missing or eliminated samples, a
charge injection inside, the CCD's edge or no background; when they are from before AGIS's
time span (`DR4_AGIS_START`), where the published sample positions are wrong;
with `agis_only`, when AGIS did not use the CCD transit (for a close pair it
rejects a third of them, by scan angle, so that is not the default); and
when `devices` (the instrument's device names) does not have theirs.
`dropped` counts them by reason.

`floor_fraction` sets the table's `noise_floor`: that fraction of the
electrons the catalogue's G flux delivers in the window's exposure, per
sample (what the image basis leaves in the wings scales with the source's
whole light).

`source` holds the source's `gaia_source` columns and `tangent_point` is
(`ra0`, `dec0`) [deg]. Extra columns of the table: `fov`, `row`, `strip`,
`gate`, `transit_id`, `centroid_pos_al` and `calculated_pos_ac` (DPAC's, mas).
"""
function dr4_epoch_images(path::AbstractString, source_id::Integer; devices=nothing, saturation=DR4_SATURATION, agis_only::Bool=false,
    floor_fraction::Real=0.0)
    h5open(path, "r") do f
        s, g = f["stars"], f["win"]
        ids = read(s["source_id"])
        si = findfirst(==(source_id), ids)
        si === nothing && throw(ArgumentError("source $source_id is not in $path"))
        source = (; (Symbol(k) => read(s[k])[si] for k in keys(s))...)
        star = read(g["star"])
        col(n) = read(g[n])
        gate_raw = col("gate")
        acq = col("ccd_acq_flags")
        w0 = col("sample_pos_al")
        mine = star .== si - 1
        reasons = (
            no_geometry=mine .& .!(isfinite.(w0) .& isfinite.(col("sample_pos_ac")) .& (col("ea_found") .!= 0)),
            gate=mine .& .!((gate_raw .>= 0) .& (gate_raw .< 16)),
            flags=mine .& ((acq .& 0xB7) .!= 0),
            before_agis=mine .& (55197.0 .+ col("ea_obs_time_tcb") ./ 86400e9 .< DR4_AGIS_START),
            not_agis=mine .& (agis_only ? (col("ea_used_by_agis_al") .== 0) : falses(length(star))),
            no_background=mine .& .!isfinite.(col("background")),
        )
        keep = mine .& .!reduce((a, b) -> a .| b, values(reasons))
        idx = findall(keep)
        tns = col("ea_obs_time_tcb")[idx] .+ round.(Int64, col("ea_bary_corr")[idx])
        tid = col("transit_id")[idx]
        strip = Int.(col("ccd")[idx])
        # group by transit id, transits in time order
        first_time = Dict{Int64,Int64}()
        for (t, id) in zip(tns, tid)
            first_time[id] = min(get(first_time, id, typemax(Int64)), t)
        end
        order = sortperm(collect(zip([first_time[id] for id in tid], tid, strip)))
        idx, tns, tid, strip = idx[order], tns[order], tid[order], strip[order]
        n = length(idx)
        gate = Int.(gate_raw[idx] .& 0x0F)
        fov, row = Int.(col("fov")[idx]), Int.(col("row")[idx])
        n_al, n_ac = Int.(col("n_al")[idx]), Int.(col("n_ac")[idx])
        device = [dr4_device(fov[i], row[i], strip[i], gate[i], n_ac[i] == 1) for i in 1:n]
        lines = dr4_gate_lines.(gate)
        exposure = lines .* DR4_TDI_PERIOD
        pix = [n_ac[i] == 1 ? 12 : strip[i] == 1 ? 2 : 1 for i in 1:n]
        vz = Float64.(col("shear_term_ac")[idx])
        raw = g["samples"][:, :, :]
        samples = map(1:n) do i
            S = Float64.(permutedims(view(raw, 1:n_ac[i], 1:n_al[i], idx[i])))            # [along scan, across scan]
            bad = falses(size(S))
            for j in 1:n_ac[i], a in 1:n_al[i]
                if S[a, j] >= saturation
                    bad[max(1, a - 2):min(n_al[i], a + 2), j] .= true
                end
            end
            S[bad] .= NaN
            S
        end
        have = devices === nothing ? trues(n) : [d in devices for d in device]
        enough = [count(isfinite, S) > 12 for S in samples]
        ok = findall(have .& enough)
        dropped = (; (k => count(v) for (k, v) in pairs(reasons))..., no_device=count(.!have), saturated=count(have .& .!enough))
        bg = Float64.(col("background")[idx]) .* pix .* exposure
        bge = [isfinite(e) ? max(e * pix[i] * exposure[i], 1.0) : max(0.2 * abs(bg[i]), 1.0) for (i, e) in enumerate(Float64.(col("background_err")[idx]))]
        table = Table(; epoch=(55197.0 .+ tns ./ 86400e9)[ok], transit=tid[ok], scan_pos_angle=col("scan_pos_angle")[idx][ok],
            parallax_factor_al=Float64.(col("parallax_factor_al")[idx])[ok], parallax_factor_ac=Float64.(col("parallax_factor_ac")[idx])[ok],
            device=device[ok], exposure=exposure[ok], samples=samples[ok], sample_pos_al=Float64.(w0[idx])[ok],
            sample_pos_ac=Float64.(col("sample_pos_ac")[idx])[ok], sample_size_al=Float64.(col("sample_size_al")[idx])[ok],
            sample_size_ac=Float64.(col("sample_size_ac")[idx])[ok], shear_term_al=Float64.(col("shear_term_al")[idx])[ok],
            shear_term_ac=vz[ok], background=bg[ok], background_error=bge[ok],
            smear_ac=[n_ac[i] == 1 ? 0.0 : vz[i] * lines[i] for i in 1:n][ok],
            noise_floor=(floor_fraction * source.phot_g_mean_flux .* exposure)[ok],
            fov=fov[ok], row=row[ok], strip=strip[ok], gate=gate[ok], transit_id=tid[ok],
            centroid_pos_al=col("ea_centroid_pos_al")[idx][ok], calculated_pos_ac=col("ea_calculated_pos_ac")[idx][ok])
        ra0, dec0 = col("ra0")[idx], col("dec0")[idx]
        return (; table, source, tangent_point=(isempty(ra0) ? NaN : first(ra0), isempty(dec0) ? NaN : first(dec0)), dropped)
    end
end
