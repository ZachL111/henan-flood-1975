# Programs

These programs lead from the original files to `data/`. They are not needed for `verify.py`.
They need NumPy, SciPy, Matplotlib, Rasterio, Numcodecs and Requests, and write to `results/`.

| Program | Work |
|---|---|
| `fetch_nasa.py`, `fetch_landsat.py` | Download the original files. NASA asks for a free account |
| `scams.py`, `null.py`, `rain.py`, `soil.py`, `cases.py` | Nimbus 6: the drop, other periods, other storms, wet ground |
| `years.py`, `esmr_maps.py`, `cells.py` | Nimbus 5: maps of each night, comparison of the years, comparison with Landsat |
| `landsat.py`, `lineup.py`, `sheet.py` | Landsat: water, lining up of pictures, the lake |
| `twodays.py`, `allyears.py`, `bandsix.py`, `fields.py` | Landsat: 21 August, all dates from 1973 to 1983, band 6, bare fields |
| `build_data.py`, `figures.py` | Write the files in `data/` and the figures |

`fetch_landsat.py` fetches bands 5 and 7 of path 133 only. The other bands and path 132 come from the same archive.
The Nimbus files are expected in `data/external/nasa/`, or in the folder named by the variable `NIMBUS_FILES`.
`data/manifest/raw_file_list.csv` lists the files of the first look, `data/manifest/nasa_files.tsv` those of the comparison.
