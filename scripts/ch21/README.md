# scripts/ch21

Scripts that produce the aggregate files behind the explorer. All run on a secure server with FIA true plot coordinates read in memory only (coordinates are deleted after sampling the zone raster). The paths in the scripts are server locations and will not run elsewhere without the restricted inputs. Outputs are zone level aggregates.

| Script | Output | What it does |
|---|---|---|
| fia_ch21_harvest.py | fia_ch21_harvest_AGG.json | Removal share per decade and foregone share above the 40% cap by zone class, plot cluster bootstrap |
| fia_ch21_harvest_noscale.py | fia_ch21_harvest_noscale_AGG.json | Same without the 10/REMPER scaling (lower bound) |
| fia_ch21_products.py | fia_ch21_products_AGG.json | Statewide product mix and carbon per m3 |
| fia_ch21_boot.py | fia_ch21_boot_AGG.json | Bootstrap draws used for the cost interval on the page |
| ch21_valuegrid.py | ch21_valuegrid_AGG.json | Value raster summed onto the 0.002 degree zone grid |
| ch21_matched.py | ch21_matched_AGG.json | Zone versus matched outside comparison (coarse and fine), exempt wetland placebo |
| ch21_balance.py | ch21_balance_AGG.json | Standardized mean differences before and after matching |
| area30.py | printed totals | Valued area and value sum of the 30 m Maine surface |

The original basal area check (`fia_ch21_ba.py`) and zone map preparation (`ch21_map_prep.py`) are in the repository root. Run notes: `RUN.md`, `RUN_matched_and_values.md`, `RUN_balance_area.md`.

Seeds: 20261214 (harvest and bootstrap runs), 20261215 (matched run). Zone class codes: 1 gap12, 2 z250, 3 s75std, 4 s75shade, 5 pfo_exempt, 6 free.
