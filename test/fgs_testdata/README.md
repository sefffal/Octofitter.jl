# FGS test files

Three files from release [v1.0](https://github.com/sefffal/pickle-fgs/releases/tag/v1.0) of
pickle-fgs (2026-12-26), unmodified. They are distributed under the MIT License,
Copyright (c) 2026 William Thompson and pickle-fgs contributors.

| File | Why |
|---|---|
| `ru_peg_fgs1r.fits` | an ordinary series: 6 epochs, filter F583W |
| `dt_cyg_fgs1r.fits` | 10 epochs through F5ND, so the cross-filter wedge enters the model |
| `ff_tau_fgs1r.fits` | 2 epochs, too few for a parallax |

To check the reader against every published file, download the release into a directory and run
the tests with `PICKLEFGS_PRODUCTS` set to it.
