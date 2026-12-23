# Hatteras 200 m ROMS

A one-way nested UCLA-ROMS setup for the North Carolina shelf and Gulf Stream:
**2 km East Coast (existing, spring 2018) -> 600 m Hatteras -> 200 m.**

![Trial experiments](docs/figures/hatteras_experiments.png)

## Start here
1. **On Expanse, today:** `bash scripts/00_find_2km_files.sh`. Expanse deletes scratch files 90 days after creation.
2. Copy `scripts/config.example.sh` to `scripts/config.sh` and fill it in.
3. Follow [docs/RUNBOOK.md](docs/RUNBOOK.md). The files you need are listed in [docs/DATA.md](docs/DATA.md).

| Step | Script | Makes |
|---|---|---|
| 0 | `00_find_2km_files.sh` | list of the 2 km run's files |
| 1 | `01_setup_roms.sh` | UCLA-ROMS at the tested version |
| 2 | `02_make_grids.sh` | 600 m and 200 m grids |
| 2b | `02b_parent_2km_rerun.sh` | 2 km rerun that saves 30-minute edge data (for tides) |
| 3 | `03_forcing.sh` | 4 km WRF winds and heat fluxes |
| 4 | `04_build_600m.sh` | 600 m case, checked and ready to submit |
| 5 | `05_build_200m.sh` | 200 m case, checked and ready to submit |

## Status
| Tested | Not yet |
|---|---|
| Steps 4 and 5 on small grids, with real model runs: the inner nest stays within 0.014 C of its parent | Any step on Expanse, or with the Intel compiler |
| Each optional feature, on a small coastal case | The full-size runs (they compile) |
| 23 h at 200 m from real 2 km surface fields | Real 3-D fields from the 2 km run |

## Layout
`scripts/` numbered steps. `tools/` case builder, checker, input preparation, ROMS patches, observation comparison.
`tests/` checks with known answers. `trial_experiments/` small process experiments. `docs/` guides.
[docs/KIT_REFERENCE.md](docs/KIT_REFERENCE.md) covers every option, the ROMS bugs fixed, and how the setup compares with published UCLA nests.

Large files (`*.nc`) stay out of git. The ROMS patches derive from UCLA-ROMS (GPL-3), so this repository is GPL-3.
