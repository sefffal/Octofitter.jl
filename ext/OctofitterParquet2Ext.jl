# ---------------------------------------------------
# OctofitterParquet2Ext — row lookup in the HipTyc catalogue's Parquet files.
# See `src/likelihoods/hiptyc-catalogue.jl`.
# ---------------------------------------------------
module OctofitterParquet2Ext

using Octofitter
using Parquet2

# One row group at a time, the key column first: the Tycho-2 file is 1 GB with
# 71 columns, and only the row group that holds the star is read any further.
function Octofitter._parquet_rows(path, column, value, columns)
    ds = Parquet2.Dataset(path)
    keep = Tuple(c for c in columns if String(c) in names(ds))
    parts = map(1:length(ds)) do i
        rg = ds[i]
        idx = isnothing(column) ? Colon() :
            findall(v -> isequal(v, value), Parquet2.load(rg, String(column)))
        idx isa Colon || !isempty(idx) || return nothing
        return NamedTuple{keep}(map(c -> Parquet2.load(rg, String(c))[idx], keep))
    end
    found = filter(!isnothing, parts)
    isempty(found) && return NamedTuple{keep}(map(_ -> [], keep))
    return NamedTuple{keep}(map(c -> reduce(vcat, [p[c] for p in found]), keep))
end

end
