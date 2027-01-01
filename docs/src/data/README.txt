Data for the tutorials.

* `gaia_dr4_epoch_astrometry_<source_id>.csv.gz`: Gaia DR4 epoch astrometry, exactly as the
  Gaia archive's DataLink service returned it on 2026-12-31 (`RETRIEVAL_TYPE=EPOCH_ASTROMETRY`,
  `DATA_STRUCTURE=DATAMODEL_GAIA`, `FORMAT=csv`), gzipped. © ESA/Gaia/DPAC.
  License: <https://www.cosmos.esa.int/web/gaia-users/license>.
  Credit: <https://www.cosmos.esa.int/web/gaia-users/credits>.
* `tutorial-data.jl`: the functions that read these files, and a single-star least-squares fit.
