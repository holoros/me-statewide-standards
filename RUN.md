# MFS Chapter 21 overlay: FIA basal area check and statewide zone map prep

Date 2026-12-15. Host ifm-kershaw (firebreather), python3 3.9 (rasterio, numpy, osgeo), run through fbq with 1 thread.

fia_ch21_ba.py reads the restricted locator table in memory on the server, samples the zone and LSOG flag rasters, and writes aggregate statistics only (release floor 20 subplots, plot cluster bootstrap 4000 draws, seed 20261214, EVALID 232401). No coordinates or plot rows are written. Basal area uses trees 5.0 in. and larger, TPA_UNADJ x 4 to subplot scale.

ch21_map_prep.py reads the 10 m regulatory class raster only (no FIA data) and writes 60 m and 150 m rank rasters and three 10 m zoom windows.

Zenodo: not applicable, intermediate analysis (aggregates stay in the project folder).
