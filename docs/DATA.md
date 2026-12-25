# Files you need

| File | Needed for | Where it should be |
|---|---|---|
| `eastcoast_grid.nc` | all steps | UNC Mac: `Desktop/DesktopOct/June25Desktop/ucla_roms/roms-tools-python/` |
| `hatteras_grd.nc` | 600 m grid position | same folder |
| `SRTM15_V2.7.nc` | real depths | Extreme SSD: `bath_products/` |
| `eastcoast_avg.2018050*.nc`, joined (about 1.3 GB a day) | quick run | UNC Mac: `Desktop/DesktopOct/NSF25OCE/`. The 9 May file is cut short: leave it out |
| `eastcoast_ini20180422` | 2 km rerun | Expanse (512 pieces, 32 x 16) |
| 2 km edge file from the 6 km run | 2 km rerun | Expanse |
| 2 km surface forcing and tide files | 2 km rerun | Expanse |
| The 2 km case folder and `.in` file | 2 km rerun | Expanse. The `.in` file lists the exact input names |
| CONUS404 | nest winds | streamed by step 3 (`pip install xarray zarr fsspec aiohttp`) |
| TPXO9 | tidal potential on the nests (optional) | needs registration at tpxo.net, then `tools/prep/make_forcing.py tides` |

**If the 6 km edge file is gone,** `make_forcing.py bry` builds 2 km edges from GLORYS instead. The result is no longer nested in the 6 km run. GLORYS has no tides, so also set `TIDES_AT_2KM_EDGE=yes` for script 02b, or no tide enters any grid.
The rebuilt 2 km case is not identical to the original, which also had edge tuning (`UB_TUNING`) on.

**Pamlico and Albemarle Sounds are land** in the 2 km grid and in the nests. With SRTM15 the grid builder keeps them so.

## The 2 km run, from its own output
Start 22 April 2018. 28,800 steps of 180 s (60 days), 80 fast steps, 512 processes.
Levels: N 100, theta_s 6, theta_b 6, hc 250. Open edges: east, north, south. v_sponge 200, ubind 0.2, bottom roughness 2 cm.
Switches: KURO, DIAGNOSTICS, TIDES, BULK_FRC, SPONGE_TUNE, SEA_ICE_NOFLUX, ADV_ISONEUTRAL. ROMS version 7b470a48.

## Where the 2 km files are on Expanse (listed on 22 December 2026)
- Weather of the 2 km run: IFS, 9 km, hourly (the header of `eastcoast_frc.201805.nc` says so), not ERA5 as the proposals say. The nests use CONUS404 (4 km WRF driven by ERA5)
- The 2 km run dips slightly below zero salinity in a few 5 m deep cells inside the mouth of Chesapeake Bay in early May (lowest -0.33 in the 600 m box; none left there by 13 June). The nest tools set these to 0.01 and say how many
- The December 2026 rerun has the same surface temperature as the August 2025 run at 1 May 01:00, nine days after the start (rms difference 0)
- Inputs: `/expanse/lustre/projects/cla342/pdamien/eastcoast`: `eastcoast_ini20180422.nc`, `eastcoast_bry.20180422.nc`, `.20180501`, `.20180601` (monthly after that), `eastcoast_frc.201804.nc` to `.201806.nc`, `eastcoast_grid.nc`
- The same folder has `32x16/` (inputs already split for 512 processes), `eastcoast_tidestpxo9.nc` and `hatteras_grd.nc`
- The May edge file is 14 GB, which fits a record about every 30 minutes, so it should already hold the tides. Confirm with `ncdump -h`
- Case folder: `/home/kenzhao/ucla-roms/Work/eastcoast`, made from `/home/pdamien/ucla-roms/Work/KUROSHIO2km`
- Source and case options: `/expanse/lustre/projects/cla342/kenzhao/roms-eastcoast` (`src`, `Work/EastCoast2km`), same as the `roms-eastcoast` repository
- `/expanse/lustre/projects/cla342/kenzhao/eastcoast` holds only inputs, split for 500 processes. No output or restart files of the August 2025 run were found on Expanse
- That `src` was edited in April 2026 (GLS mixing). The edits do not act with this case's KPP mixing. One has a typing error, `do j=jstr,iend` in `pre_step3d4S.F` line 594 (should be `jend`): harmless here, wrong with the nonhydrostatic option (`NHMG`)

The original run had tidal potential but no tides added at the edges, and no rivers. The grid with `river_flux` in it (`ucla-roms-main/Work/eastcoast`) is a different version: its coast and depths do not match the run. Use the one in `roms-tools-python`, whose coast matches the output exactly.

## PEACH observations (April 2017 to November 2018), all public
- Current profiles and moored temperature and salinity: https://doi.org/10.5281/zenodo.6383219 (338 MB)
- Buoys and heat fluxes: https://doi.org/10.5281/zenodo.6383242
- Radar surface currents: https://doi.org/10.5281/zenodo.7044816. Not for cross-shelf flow at the northern shelf break, nor for Gulf Stream speed off the Cape (Han 2023, ch. 3)
- Echo sounders: https://doi.org/10.5281/zenodo.4793402
- Spray gliders: https://doi.org/10.21238/S8SPRAY0880
- 800 m data-assimilative model, daily, 2018 (Mao and He): https://doi.org/10.5061/dryad.dv41ns260 (269 GB, needs a Dryad login)
