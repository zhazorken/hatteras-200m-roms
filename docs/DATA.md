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

## Where the 2 km files were on Expanse (notes of July 8, 2025; not checked since)
- Inputs: `/expanse/lustre/projects/cla342/pdamien/eastcoast`: `eastcoast_ini20180422.nc`, `eastcoast_bry.20180422.nc`, `.20180501`, `.20180601` (monthly after that), `eastcoast_frc.201804.nc` to `.201806.nc`, `eastcoast_grid.nc`
- Case folder: `/home/kenzhao/ucla-roms/Work/eastcoast`, made from `/home/pdamien/ucla-roms/Work/KUROSHIO2km`
- A copy of the case options is in the `roms-eastcoast` repository, `Work/EastCoast2km`

The original run had tidal potential but no tides added at the edges, and no rivers. The grid with `river_flux` in it (`ucla-roms-main/Work/eastcoast`) is a different version: its coast and depths do not match the run. Use the one in `roms-tools-python`, whose coast matches the output exactly.
