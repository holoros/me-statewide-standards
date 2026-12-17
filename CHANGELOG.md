# Changelog

All changes land through pull requests on main (squash merged). Dates are 2026.

## 15 to 17 December

- Basal area check and zone map prep (`fia_ch21_ba.py`, `ch21_map_prep.py`).
- Explorer site under `docs/`: statewide map, cost and benefit model, AOI and shapefile upload, scenarios, 95% intervals from a plot cluster bootstrap, FIA or raster stock, species rasters, stream threshold stress test, counties and townships.
- QA and red team fixes: units, accessibility, species binomials, GAP 1 and 2 off by default (headline $2.89M, 95% interval $1.28M to $4.77M), no-scaling lower bound in the limits text.
- Scripts and run notes added under `scripts/ch21/`.
- Matched comparison with exempt wetland placebo (`ch21_matched.py`); additionality and value reconciliation notes on the page.
- Red team wording fixes; balance check (`ch21_balance.py`) and 30 m area check (`area30.py`); the fine match pooled interval includes no difference.
- Repository README and docs notes.

Merged branches were deleted; only `main` remains.
