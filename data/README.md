# Data

| File | Contents | Source |
|---|---|---|
| `landsat_lake.npz` | Stored numbers of bands 5 and 7 around the lake on twelve dates, band 4 on three and band 6 on three, on a common grid of 60 m (UTM zone 49, 0 is no data) | U.S. Geological Survey, Landsat 1-5 MSS Level-1 Collection 2, through Microsoft Planetary Computer |
| `landsat_two_dates.npz` | The same for 29 June and 22 August 1975 over the whole area compared | same |
| `landsat_scale.json` | Scene names, and the numbers that turn stored numbers into reflectance | same |
| `landsat_all_dates.csv` | Water in the place of the lake in 60 pictures of path 133, row 36 | measured with `programs/allyears.py` |
| `esmr_nights.npz` | Maps of 24 nights at 19.35 GHz on cells of 0.25 degrees, each relative to the plain at 34.2 to 35.4 N. Three have faults and are not used: 10 and 29 August 1973, 11 August 1974 | NASA GES DISC, ESMRN5L1 |
| `esmr_grids_first.npz` | Maps of the first look at the data, 24 December 2026 | same |
| `scams_passes.npz` | Brightness temperatures at 22.235 and 31.65 GHz on a net of 0.5 degrees, for 329 passes | NASA GES DISC, SCAMSN6L2 |
| `soil_moisture_at_passes.npz` | Soil moisture of the top 7 cm at the hours of the passes | ERA5, Copernicus Climate Change Service, public copy on Google Cloud |
| `storms.csv`, `rain_august_1975.csv` | Other storms, and daily rain in August 1975 in mm | NOAA, GHCN-Daily |
| `rivers.csv` | River lines | OpenStreetMap contributors, Open Database License |
| `manifest/` | Lists of the original files with checksums | |

Landsat and NASA data and GHCN-Daily are free to use. ERA5 contains modified Copernicus Climate Change Service information. The
river lines are under the [Open Database License](https://opendatacommons.org/licenses/odbl/1-0/).
