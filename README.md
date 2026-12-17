# me-statewide-standards

Cost and benefit explorer for the Maine Statewide Standards (MFS Chapter 21, 01-669), built on US Forest Service FIA remeasured subplots and the standing timber value product.

Live explorer: https://holoros.github.io/me-statewide-standards/ (GitHub Pages, served from `docs/` on `main`).

## What it does

The explorer overlays the Chapter 21 zones (250 ft zone, 75 ft standard zone with the Option 1 harvest cap, shade only zone, exempt forested wetlands) on the mapped forest and estimates, per year, the value of removal above the cap, the volume left standing, carbon and the other benefits, with prices, discount rate and options set by the user. Users can draw or upload an area of interest, choose between FIA based and raster based stock, and switch scenarios. Default headline: annual cost $2.89M, 95% interval $1.28M to $4.77M (plot cluster bootstrap, 1,000 draws, GAP 1 and 2 off).

## How to read the estimate

The cost is the value of removal above the 40% per decade cap if observed cutting were held to the cap. It is not harvest shown to be lost. A matched comparison against forest outside the zones (coarsened exact matching on ownership, forest type, stocking, slope, wetness and county, with exempt forested wetlands as a placebo) puts cutting above the cap about 40% lower in the limited zones (ratio 0.57, 95% interval 0.25 to 0.95). With wetness, slope and county balanced the interval includes no difference (ratio 0.53, 0.26 to 1.10), so the cost caused by the rule is between near zero and roughly $2M per year. Decade scaled levels are upper bounds; the unscaled run gives about half the foregone share.

Standards apply in organized towns that adopted them; the Land Use Planning Commission differs.

## Value totals

Zenodo product, Maine: $7,886M on 6.45 Mha. The 240 m map grid sums to $9.02B on 7.47 Mha because partly forested cells count as whole; the explorer rescales the grid to $7.89B. The 30 m v6 2022 surface values 5.23 Mha and sums to $7.48B, which supports the rescale.

## Layout

`docs/` is the static site (all libraries self hosted in `vendor/`). `docs/data/` holds aggregate JSON only. `scripts/ch21/` holds the firebreather scripts and run notes: harvest and no-scale harvest, product mix, bootstrap, value grid, matched comparison (`ch21_matched.py`), balance check (`ch21_balance.py`) and the 30 m area check (`area30.py`). `fia_ch21_ba.py` and `ch21_map_prep.py` are the original basal area check and zone map prep.

## Restricted data

The scripts read FIA true plot coordinates on a server only, sample rasters at them, delete the coordinates and write zone level aggregates. No coordinates, plot identifiers, JDI parcel data, New Brunswick licensed records or tokens are in this repository. The scripts will not run elsewhere without the restricted inputs.

## Status

Draft. Public release under the University of Maine name needs a MarCom check. Zenodo deposit is not made. Value layer: CONUS standing value v7.0.0, doi 10.5281/zenodo.23110262 (CC-BY).
