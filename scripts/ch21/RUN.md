# Chapter 21 FIA scripts (firebreather)

Run 14 to 15 December 2026 on firebreather (Debian 11, python3 with pandas, numpy, rasterio, pyproj), through fbq. Seed 20261214 for the plot cluster bootstrap.

fia_ch21_products.py, fia_ch21_harvest.py, fia_ch21_boot.py and ch21_valuegrid.py produce the zone level aggregate JSON files in docs/data. fia_ch21_harvest_noscale.py is the same harvest estimate with no 10 / REMPER scaling, used as the lower bound on foregone share (all forest at the 40% cap: 2.6%, 95% interval 2.2 to 3.0, against 5.2%, 4.5 to 6.0, scaled).

Restricted data. The scripts read FIA true plot coordinates from a server side directory under ~/restricted and sample the Chapter 21 zone raster at them. The coordinates are never written, printed or returned; the coordinate arrays are deleted after sampling, and every output is an aggregate by zone class (plot cluster bootstrap summaries). The paths in the scripts point to server locations only and will not run elsewhere without the restricted inputs. No coordinates, plot identifiers or tokens are in this repository.

Inputs are not distributed. Zenodo: not applicable (Aaron decides on any deposit).
