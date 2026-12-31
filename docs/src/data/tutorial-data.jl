# Data loading for the absolute-astrometry tutorials. `include`d by those pages.
# The DR4 part is explained on the "Gaia DR4 Epoch Astrometry" page.
using CSV, DataFrames

"The Gaia archive's DataLink address for one source's DR4 epoch astrometry."
dr4_epoch_astrometry_url(source_id) =
    "https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_ASTROMETRY" *
    "&ID=$source_id&RELEASE=Gaia+DR4&DATA_STRUCTURE=DATAMODEL_GAIA&FORMAT=csv"

"Read that file. Its per-CCD columns are text, `(v1, v2, …)`; turn them into vectors."
function read_dr4_epoch_astrometry(file)
    parsevalue(s) = s == "true" ? true : s == "false" ? false :
                    s in ("", "null") ? missing :
                    something(tryparse(Int64, s), tryparse(Float64, s))
    parsearray(s) = parsevalue.(split(strip(s, ['(', ')']), ", "))
    ccd = CSV.read(file, DataFrame; stringtype=String)
    isarray(s) = !ismissing(s) && startswith(s, "(")
    for col in names(ccd, Union{Missing,AbstractString})
        any(isarray, ccd[!, col]) && (ccd[!, col] = passmissing(parsearray).(ccd[!, col]))
    end
    return ccd
end

"The DR4 epoch astrometry shipped with this documentation."
tutorial_dr4(source_id) = read_dr4_epoch_astrometry(
    joinpath(@__DIR__, "gaia_dr4_epoch_astrometry_$source_id.csv.gz"))

"""
Weighted least-squares fit of a single star (position, proper motion, parallax) to
reduced DR4 transits; `acceleration=true` adds a constant acceleration on the sky.
"""
function five_parameter_fit(transits; ref_epoch=57936.375, acceleration=false)
    t = (transits.epoch .- ref_epoch) ./ 365.25
    s, c = sind.(transits.scan_pos_angle), cosd.(transits.scan_pos_angle)
    X = [s c s.*t c.*t transits.parallax_factor_al]
    acceleration && (X = [X s.*t.^2 c.*t.^2])
    w = 1 ./ transits.centroid_pos_error_al
    p = (w .* X) \ (w .* transits.centroid_pos_al)
    ra_offset, dec_offset, pmra, pmdec, plx = p
    residuals = transits.centroid_pos_al .- X * p
    return (; ra_offset, dec_offset, pmra, pmdec, plx, residuals)
end

# --- HipTyc v0.5 rows ------------------------------------------------------------------
# Rows copied out of the catalogue files. Everything the pages know about where
# HipTyc rows come from is in these two functions.
_hiptyc_csv(name) = CSV.read(joinpath(@__DIR__, name), DataFrame; comment="#")

"The `hipparcos.parquet` row of one star."
tutorial_hiptyc_hipparcos(hip) = only(filter(:hip => ==(hip),
    _hiptyc_csv("hiptyc-v0.5-hipparcos-rows.csv")))

"The `tycho2.parquet` row of one star, with its scan design and transit table."
function tutorial_hiptyc_tycho2(tyc, hip)
    row = only(filter(:tyc => ==(tyc), _hiptyc_csv("hiptyc-v0.5-tycho2-rows.csv")))
    design = only(filter(:tyc => ==(tyc), _hiptyc_csv("hiptyc-v0.5-tycho2-design-rows.csv")))
    transits = _hiptyc_csv("hiptyc-v0.5-tycho2-transits-hip$hip.csv")
    return (; row, design, transits)
end
