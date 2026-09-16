# Code — organized by Methods subsection

Twelve subsections (S1.1–S1.12; S1.13 is the data/code-availability
statement itself, not code) mirroring `manuscript/Section2_supplementary.md`.
Each folder holds the primary script(s) that produced the numbers in that
section, copied from the working repo above `submission/` (not itself
part of this submission repo).

## What's genuinely portable here, and what isn't

**`lib/`** is a standalone, dependency-free (beyond numpy/pandas/
statsmodels) shared numerical library — harmonic fitting, circular
statistics, Colwell predictability, cue reliability, trend tests,
spectral slope, photoperiod, bootstrap CIs. It has no path dependencies
on the rest of the repo and was verified to import and run correctly
from this exact location (see below).

**Every analysis script's `lib` import was mechanically redirected** from
the original `sys.path.insert(0, str(ROOT / "src"))` to
`sys.path.insert(0, str(Path(__file__).resolve().parents[1]))`, i.e. this
folder's own `lib/`, so each script now finds the shared library locally
rather than needing the original repo layout. This is a single, uniform,
mechanical substitution applied identically everywhere — not a rewrite of
any script's logic — and confirmed not to break parsing (`py_compile`)
for all 30 copied scripts.

**What is NOT included, and why the scripts still can't run end-to-end
from here alone**: per the scope decided for this submission repo (see
`../README.md`), bulk daily SST data and most intermediate per-analysis
tables are not copied in — only the final Tables S1-S20
(`../tables/*.csv`). Every script below still reads its *inputs* via a
`ROOT = Path(__file__).resolve().parents[N]` pattern pointing at
`extension/data/`, `extension/axes81/tables/`, etc., which do not exist
under `submission/`. Running these end-to-end requires the full working
repo and its data archive (consistent with the manuscript's own S1.13
data/code availability statement: code and per-site daily series are
both needed together, and archived together). A few scripts also load a
*sibling* script directly via `importlib.util.spec_from_file_location`
(e.g. the harmonic-decomposition script loads
`extension/scripts/16_taskE4_distributional_analysis.py` this way) —
those cross-script references were left as-is, pointing at the original
repo layout, for the same reason: fixing them without the data to verify
against would be editing scientific code blind.

## What was actually verified, not just copied

- **`lib/`**: fresh import of all 12 modules from this exact location, confirmed clean.
- **`S1.5_photoperiod/01_validate_daylength.py`**: actually *run* (not just imported) from this location — it's self-contained (deterministic given latitude, no external data). All 7 checks passed, reproducing the exact figures quoted in Methods S1.5 (equator ~12.1h, 66.5°N June solstice 24.000h, 66.5°N December 2.236h with the polar-night boundary confirmed at 67.4°N, etc.).
- **All other scripts**: syntax-valid (`py_compile`) and the `lib` import path fixed and verified working (per the daylength script above using the identical pattern), but not run end-to-end here, because their data inputs are intentionally not part of this submission repo.

## Subsection index

| Folder | Methods | Scripts | Feeds |
|---|---|---|---|
| `S1.1_data_retrieval/` | Data source and retrieval | `14_taskE2_full_retrieval.py` | raw per-site daily SST (not included) |
| `S1.2_site_selection/` | Site selection | `11_taskE1_nearest_ocean_pixel.py`, `12_taskE1_site_selection.py` | Table S1 |
| `S1.3_harmonic_decomposition/` | Harmonic decomposition | `01_axes81_per_site_year_fits.py` | Table S2 (M, A1, phase columns) |
| `S1.4_circular_statistics/` | Phase and circular statistics | `02_axes81_trends_and_levels.py` | Tables S2, S4-S6, S7 |
| `S1.5_photoperiod/` | Photoperiod | `01_validate_daylength.py`, `02_photoperiod_amplitude.py`, `03_solstice_lag.py`, `04_photoperiod_rate_at_peak.py` | Table S2 (daylength/solstice columns), Table S20 |
| `S1.6_cue_reliability/` | Cue reliability | `15_taskE3_site_metrics.py` | Table S2 (rho columns), Tables S9-S11 |
| `S1.7_colwell_predictability/` | Colwell predictability | `02_axes81_trends_and_levels.py` (same script as S1.4; also computes Colwell P) | Table S2 (colwell columns) |
| `S1.8_trend_estimation/` | Trend estimation | `01_checkA_step_model.py` | Table S2 (step columns), Table S13 |
| `S1.9_pooling_spatial_dependence/` | Pooling, spatial dependence, uncertainty | `03_axes81_pooling.py`, `04_axes81_breakpoint.py`, `01_check1_spatial_rho_pooling.py`, `01_taskA2_validate_moving_block_bootstrap.py` | Table S3, S8c, S9-S10 |
| `S1.10_changepoint_detection/` | Changepoint detection, artefact screen | `07_taskA_changepoint_detection.py`, `08_taskG_contamination_screen.py`, `17_taskE5_changepoint_maps.py` | Table S2 (cp_ columns), Table S14-S15 |
| `S1.11_estimator_validation/` | Estimator validation | `audit_03..13_*.py` (consolidated independent reimplementation) | the "23/23 checks passed" claim (S1.11) |
| `S1.12_spectral_structure/` | Spectral structure | `16_task8_spectral_validation.py` | Figure S9 |

`S1.7`'s script is a byte-identical copy of `S1.4`'s (the original
pipeline computes trends, circular statistics, and Colwell predictability
in one combined script) — kept in both folders rather than one, so each
subsection folder is self-contained per the reorg's own design goal,
at the cost of one duplicated file.
