module Octofitter


using Printf
using Tables, TypedTables
using Distributions, DistributionsAD
using Bijectors
using AbstractMCMC
using AdvancedHMC
using NamedTupleTools
using ForwardDiff
using DifferentiationInterface
# Only for `register_size()`, which sets the ForwardDiff chunk-width ceiling
# in `__init__` (see logdensitymodel.jl).
import HostCPUFeatures
using Logging
using Statistics
using StatsBase
using NamedTupleTools
using OrderedCollections
using KernelDensity
using LinearAlgebra
using TOML

# Many users are unfamiliar with Julia, and they want to load their data from CSV.
# We export the CSV package to help them on their journey.
using CSV
export CSV

using Reexport
@reexport using PlanetOrbits

export Table, FlexTable

export KernelDensity

# TypedTables used internally; extensions should import directly

using Base.Threads: @threads
using StaticArrays 
using MCMCChains: MCMCChains, Chains
using Random
using DataDeps
using RuntimeGeneratedFunctions
RuntimeGeneratedFunctions.init(@__MODULE__)

using Bumper

# Masses are in solar masses throughout: PlanetOrbits v1 dropped the
# per-planet `M` bookkeeping, so there is one mass unit and `msun`, `mjup`,
# `mearth` (re-exported above) are plain multiplicative constants —
# `mass = 5.3mjup`.
const mjup2msol = PlanetOrbits.mjup   # deprecated alias; masses are M⊙ now

# Re-export the Chains constructor.
export Chains
export describe
include("units.jl")
include("distributions.jl")

# The model layer. Order matters only in that types must exist before the
# constructors that assert on them; the `@variables` machinery and the
# observation types refer to each other only inside function bodies.
include("model/variables.jl")
include("model/refs.jl")
include("model/obs.jl")
include("model/corrections.jl")
include("model/nodes.jl")
include("macros.jl")
include("model/codegen.jl")
include("model/rejections.jl")
# After codegen: reuses its `BumpAlloc`, and the names it emits are the ones
# the code generator agrees to expose (`INTERIM_SYSTEM_VAR`).
include("model/anchored-frame.jl")

# Helper for checking tables are well-formed
equal_length_cols(tab) = allequal(length(getproperty(tab, col)) for col in Tables.columnnames(tab))

"""
    materialize_cols(tab) -> Table

A `Table` whose every column is a plain `Vector`.

`CSV.read` returns `SentinelArrays.ChainedVector` columns when Julia is
started with multiple threads — the file is parsed in chunks and the chunks
are chained rather than copied. Those are perfectly good `AbstractVector`s
until something takes a row view and indexes into it per epoch, which is what
every likelihood's inner loop does, and which trips
`AssertionError: wrong ChainedVectorIndex`.

Collecting once at construction is cheap (it is the data you were going to
hold anyway) and makes an observation independent of how many threads the
user happened to start Julia with. `collect` on a `Vector` is a copy, not a
no-op, but these tables are small and the copy happens once per model build.
"""
function materialize_cols(tab)
    cols = Tables.columnnames(tab)
    return Table(NamedTuple{Tuple(cols)}(
        Tuple(collect(Tables.getcolumn(tab, c)) for c in cols)))
end

include("gaia-utils.jl")

# Shared front-ends first: `skypath.jl` (five-parameter LSQ + offset
# accumulation) and `sky-offset.jl` (the rotate-and-scale block, §2.A of
# `design/observation-types-migration.md`) are used by the likelihoods that
# follow, so nothing downstream has to grow a private copy.
include("likelihoods/skypath.jl")
include("likelihoods/sky-offset.jl")

include("likelihoods/relative-astrometry.jl")
include("likelihoods/radial-velocity.jl")
include("likelihoods/photometry.jl")
include("likelihoods/priors-dynamical.jl")
include("likelihoods/gaia-dr4-transits.jl")
include("likelihoods/gaia-dr4.jl")
include("likelihoods/hipparcos-iad.jl")
include("likelihoods/hipparcos-obs.jl")
include("likelihoods/hipparcos-legacy.jl")
include("likelihoods/tycho-legacy.jl")
include("likelihoods/hiptyc-catalogue.jl")
include("likelihoods/g23h.jl")
# `HGCAObs` is a helper constructor over `G23HObs`; it must see it.
include("likelihoods/hgca-compat.jl")
# HST FGS epoch astrometry. Uses the `skypath.jl` / `sky-offset.jl` front-ends
# and the DR3 metadata pulled in by the Gaia likelihoods above.
include("likelihoods/fgs-pickle.jl")
# O'Neil 2019 priors dispatch on every likelihood above, so they come last.
include("likelihoods/prior-observable.jl")

include("logdensitymodel.jl")
include("chains.jl")
include("plotting-api.jl")
include("initialization.jl")
include("sampling.jl")

# Machinery over a fitted model rather than observation types of its own.
include("cross-validation.jl")
include("sbc.jl")
include("completeness.jl")
include("io.jl")
include("io-orbitize.jl")
# Needs `_query_gaia_dr3`/`_gaia_cache_path` (gaia-utils.jl), `result2mcmcchain`
# (chains.jl) and `initialize!` (initialization.jl).
include("nss.jl")
include("sonora.jl")
include("BHAC.jl")
include("deprecations.jl")

# `src/legacy/` holds the v1 sources, unmodified and deliberately not
# included, so that each port is a diff rather than a rewrite. It is being
# emptied out: the observation types listed in
# `design/observation-types-migration.md` §1.2 now have homes in
# `src/likelihoods/` and in the top-level files included above, and a legacy
# file whose replacement has landed is dead reference material rather than a
# to-do. Some of it will never be ported by design — `orbit-models.jl` and
# `parameterizations.jl` are retired, the HGCA modelling stack
# (`hgca.jl`, `hgca-linfit.jl`) is subsumed by `G23HObs`, and
# `LightCurveObs`/TTV is out of scope here. See `docs/src/v9-migration.md`
# for the user-facing v1 → v2 mapping.

"""
    using Pigeons
    chain, pt = octofit_pigeons(model; n_rounds, n_chains=16, n_chains_variational=16)

Sample with parallel tempering (Pigeons.jl), for posteriors that are
multimodal or that HMC explores badly — widely separated orbit families,
detection-limit and completeness models, and anything with a discrete
variable. `Pigeons` must be loaded by the user; the methods live in a package
extension.

`n_rounds` is required: Pigeons runs `2^n_rounds` scans, doubling each round.

```julia
using Octofitter, Pigeons
model = Octofitter.LogDensityModel(sys)
chain, pt = octofit_pigeons(model, n_rounds=10)
```

For expensive models on a multi-core machine, pass `cores=N` to run the
sampler in `N` separate worker processes instead of threads:

```julia
chain, pt = octofit_pigeons(model, n_rounds=10, cores=8)
```

This is often about twice as fast for models that are slow to evaluate (many
RV epochs, Gaia-Hipparcos absolute astrometry, images), at the cost of a
minute or two of startup per run while the workers load packages and compile
the model — so it is not worth it for small models, and a hint is printed
when one path or the other looks clearly better. Results checkpoint each
round under `results/` in the current directory, and the same
`(chain, pt)` is returned. Packages beyond Octofitter and its companion
packages that are needed to reconstruct the model in a worker (rare) can be
listed with `dependencies=[SomePackage]`.

`cores` is a total budget. By default each worker process uses one core; for
models with thousands of epochs, `threads_per_process=2` (or 4) splits the
budget into fewer workers that each also thread the trajectory solve —
`cores=16, threads_per_process=2` runs 8 workers × 2 threads. Chains within
a worker sample one after another, so only reach for this once there is
already one worker per chain: trading workers for threads on a
chain-starved budget loses more parallelism than the threaded solve wins
back.

`pt` is the Pigeons `PT` object, so `Pigeons.stepping_stone(pt)` gives the log
evidence *ratio* against the reference (the prior-only model built by
[`prior_only_model`](@ref)). For a log evidence, add the reference's own
normalization — see `prior_only_model`'s `exclude_all=true` note.

Also accepts a `Pigeons.Inputs` or an existing `Pigeons.PT` (to continue a run
after `Pigeons.increment_n_rounds!`).

See also [`octofit`](@ref).
"""
function octofit_pigeons end

export octofit_pigeons


include_dependency("../Project.toml")
const ROOT_DIR = normpath(joinpath(@__DIR__, ".."))
const OCTO_VERSION = VersionNumber(TOML.parsefile(joinpath(ROOT_DIR, "Project.toml"))["version"])
const OCTO_VERSION_STR = "v$(string(OCTO_VERSION))"

function __init__()

    # The single-chunk bound follows the host's SIMD register size. Set here,
    # not at precompile time, so a depot shared across heterogeneous cluster
    # nodes gets the right value on each of them. `CHUNK_WIDTH_MAX` — the width
    # used once we must split — stays at its AVX2-calibrated 24 on every
    # machine measured so far; see logdensitymodel.jl.
    CHUNK_SINGLE_MAX[] = _default_chunk_single_max()

    if isinteractive() && get(ENV, "CI", "") != "true"
        @info """\
Welcome to Octofitter $(OCTO_VERSION_STR) 🐙
Check for new releases: https://github.com/sefffal/Octofitter.jl/releases/
Read the documentation: https://sefffal.github.io/Octofitter.jl/$(OCTO_VERSION_STR)
"""
    end

    if isinteractive() && get(ENV, "CI", "") != "true" && Threads.nthreads() == 1
        @info """\
Note: Julia was started with only one thread. Some models may run faster if you supply multiple threads.
To enable multithreading, run:

        julia --threads=auto

or set the environment variable `JULIA_NUM_THREADS=auto` and restart julia.
"""
    end


    # if running on a Mac, prompt users to load AppleAccelerate
    if Sys.isapple()
        apple_accelerate_loaded = 
            any(contains("Accelerate.framework"), getfield.(BLAS.get_config().loaded_libs, :libname))
        if !apple_accelerate_loaded && isinteractive() && get(ENV, "CI", "") != "true" 
            @info """\
Note for macOS users of Octofitter: Some models may run faster if you use Apple's optimized math libraries.
To enable these optimizations, run:

    julia> using AppleAccelerate

Place `using AppleAccelerate` at the start of your script to suppress this message.
            """
        end
    end

    # Some octofitter likelihoods can cause errors when nansafe_mode isn't set to true.
    nansafe_mode = load_preference(ForwardDiff, "nansafe_mode")
    if isnothing(nansafe_mode) || !nansafe_mode
        set_preferences!(ForwardDiff, "nansafe_mode" => true)
    end

    # JPL Horizons seems to allow their SSL certifcates to expire all the time.
    # We have to disable certificate checking in order to be able to query it
    # consistently
    if !haskey(ENV, "JULIA_NO_VERIFY_HOSTS")
        ENV["JULIA_NO_VERIFY_HOSTS"] = "**.nasa.gov"
    end

    # List DataDeps here.
    # These are optional, automatic downloads required for certain
    # functionality.
    _register_hiptyc_datadeps()

    register(DataDep("HGCA_eDR3",
        """
        Dataset: Hipparcos Gaia Catalog of Accelerations
        Author: Brandt et al
        License: arXiv.org Non-exclusive license to distribute
        Website: https://arxiv.org/abs/2105.11662

        A catalog by Brandt et al containing cross calibrated proper motions
        between Hipparcos and GAIA eDR3.

        File size: 19MiB
        """,
        # "http://physics.ucsb.edu/~tbrandt/HGCA_vEDR3.fits", # file is now 404
        "https://raw.githubusercontent.com/t-brandt/orvara/master/HGCA_vEDR3.fits",
        "23684d583baaa236775108b360c650e79770a695e16914b1201f290c1826065c"
    ))

    register(DataDep("HGCA_DR2",
        """
        Dataset: Hipparcos Gaia Catalog of Accelerations
        Author: Brandt et al
        License: arXiv.org Non-exclusive license to distribute
        Website: https://arxiv.org/abs/2105.11662

        A catalog by Brandt et al containing cross calibrated proper motions
        between Hipparcos and GAIA eDR3.

        File size: 19MiB
        """,
        "https://content.cld.iop.org/journals/0067-0049/241/2/39/revision1/apjsab13b2fits.tar.gz",
        "a42b2046ba572c5cd74121a2d9c09b2baba1a63c2ab406b9c673c2544b8ee47a",
        post_fetch_method=unpack
    ))

    register(DataDep("SonoraBobcatEvoPhot",
        """
        Dataset: Sonora Bobcat: cloud-free, substellar atmosphere models, spectra, photometry, evolution, and chemistry
        Author: Marley et al
        License: Creative Commons Attribution 4.0 International
        Website: https://zenodo.org/record/5063476

        ``Presented here are models for non-irradiated, substellar mass objects belonging to the Sonora model series, described in Marley et al. (2021).''
        
        This download contains just the thermal evolution and photometry tables.

        File size: 1MiB
        """,
        "https://zenodo.org/record/5063476/files/evolution_and_photometery.tar.gz?download=1",
        "2198426d1ca0e410fda7b63c3b7f45f3890a8d9f2fcf0a3a1e36e14185283ca5",
        post_fetch_method=unpack
    ))

    register(DataDep("Whereistheplanet",
        """
        Dataset:     Planet astrometry and orbit fits from whereistheplanet.com
        Author:      Wang et al.
        License:     BSD-3 Clause
        Website:     https://github.com/semaphoreP/whereistheplanet

        File size: 10MiB
        """,
        "https://github.com/semaphoreP/whereistheplanet/archive/refs/heads/master.zip",
        # "c02e7c601dc94d7acd0c58398b518038b036d1507f790f3419b574b39d515197",
        post_fetch_method=unpack
    ))

    register(DataDep("Hipparcos_IAD",
        """
        Dataset: The Hipparcos 2 Catalog -- intermediate astrometry data
        Author: Van Leeuwen and Michalik

        Website: https://www.cosmos.esa.int/web/hipparcos/hipparcos-2

        > Van Leeuwen and Michalik (2021) have provided a human readable version of the IAD of the Java tool in a 
        > zip file [warning: ~350 MB]. The data is provided as one ASCII file per star. An eleven line header gives
        > auxiliary information together with the astrometric reference parameters. The rest of each file is mostly
        > identical to the IAD format of the DVD: it provides the individual observations of this star expressed as
        > abscissa residuals against the astrometric reference solution. This data is currently not available from
        > the ESA legacy archive.

        File size: 332MiB
        """,
        "https://www.cosmos.esa.int/documents/532822/6470227/ResRec_JavaTool_2014.zip/a58ad12e-cffb-f959-0ed5-2ae26899f61a?t=1631109433177&download=true",
        "db850403b396ebfa493a5f457530edfac2c2fab33ad2c8795eb70c0e5a828b59",
        post_fetch_method=unpack
    ))

    register(DataDep("DE440_Ephemeris",
        """
        Dataset: JPL Development Ephemeris DE440
        Author: NASA Jet Propulsion Laboratory
        License: Public Domain
        Website: https://naif.jpl.nasa.gov/

        High-precision planetary ephemeris from NASA JPL covering years 1550-2650 CE.
        Used for calculating Earth's barycentric position relative to the Solar System Barycenter.
        Replaces online NASA Horizons queries with offline SPICE calculations.

        File size: 128MiB
        """,
        [
            "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de440.bsp",
            "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/lsk/naif0012.tls"
        ],
        "c340a944068f6ffdb3b2ce755cf736895917b0251a175c4578a36abb9ffdc72e"
    ))

    register(DataDep("BHAC15_GAIA",
        """
        Dataset: BHA15 Isochrone models
        Author: Isabelle Baraffe, Derek Homeier, France Allard, and Gilles Chabrier
        Publication: "New evolutionary models for pre-main sequence and main sequence low-mass stars down to the hydrogen-burning limit"

        """,
        "https://perso.ens-lyon.fr/isabelle.baraffe/BHAC15dir/BHAC15_iso.GAIA",
        "43ba70b5ae87d32fdc2cd8b1346ad705b24c97d17b223510aa8a7bc8d753ab76"
    ))

    register(DataDep("G23H_Catalog",
        """
        Dataset: G23H - Calibrated Gaia DR2, DR3, and Hipparcos Catalog
        Author: Thompson et al.
        License: Creative Commons
        Website: http://dx.doi.org/10.11570/26.0002

        A composite catalog combining calibrated proper motions from Hipparcos, Gaia DR2, and Gaia DR3,
        along with astrometric excess noise calibration and RV variability data from the 'paired' catalog.

        This catalog enables joint modeling of:
        - Hipparcos proper motions and intermediate astrometric data (IAD)
        - Hipparcos-Gaia proper motion anomaly (from HGCA)
        - Calibrated Gaia DR2 proper motions
        - DR3-DR2 scaled position differences
        - Gaia DR3 proper motions
        - Gaia astrometric excess noise (RUWE/UEVA)
        - Gaia RV variability constraints

        For use with GaiaHipparcosUEVAJointObs likelihood objects.

        WARNING: This is a large file (~14 GB). Download may take considerable time.
        For local testing, you can pass a local file path directly to the catalog parameter.

        File format: Apache Arrow (feather)
        File size: ~14 GB
        """,
        "https://www.canfar.net/storage/vault/file/AstroDataCitationDOI/CISTI.CANFAR/26.0002/data/G23H-v1.0.feather",
        # No hash verification for this large file - users should verify integrity manually
    ))

    register(DataDep("G23H_DR2Transits",
        """
        Dataset: G23H DR2 matched-transit sidecar
        Author: Thompson et al.
        License: Creative Commons
        Website: http://dx.doi.org/10.11570/26.0016

        A mandatory companion table to the G23H catalog (26.0002) carrying the
        Gaia DR2 astrometric matched-transit count, keyed on `gaia_source_id`.
        This count is not present in the published G23H catalog but is required
        by the G23HObs likelihood to size the Gaia DR2 epoch selection in its
        epoch-marginalization prior (the DR2-used transit set is selected from
        the DR2 window separately from the DR3-used set).

        Columns:
        - gaia_source_id                       :: Int64  (join key)
        - astrometric_matched_observations_dr2 :: Int    (DR2's name for the
              number of FoV transits matched to the source — renamed
              `astrometric_matched_transits` in (E)DR3 — so directly comparable
              to the DR3 count.)

        G23HObs errors if a modeled source is absent from this sidecar; there is
        no fallback. File format: Apache Arrow (feather), ~300 MB.
        For local testing, pass a path or table via the `dr2_transits_catalog`
        keyword of G23HObs instead of downloading.
        """,
        "https://www.canfar.net/storage/vault/file/AstroDataCitationDOI/CISTI.CANFAR/26.0016/data/G23H-v1.0.dr2_matched_observations.feather",
        # No hash verification for this large file - users should verify integrity manually
    ))

    return
end
end
