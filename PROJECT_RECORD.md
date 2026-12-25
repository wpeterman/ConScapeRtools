# Project record: ConScapeRtools

## Current state
_Rewritten at the end of each session. Last updated 2026-12-24._

- **Status.** Committed on branch `docs-house-style` as version 0.4.35 on 2026-12-24, one commit holding the documentation overhaul (rewritten help pages, vignettes v01 to v04, README, glossary, WORDLIST, NEWS) and the fixes for bugs 1 to 3 (cell rounding, untiled results tied to `out_dir`, zero-affinity target tiles). Not pushed and not merged into `main`. Final check results are in the 2026-12-24 bug-fix entry.
- **Next.** Push the branch and open a pull request into `main` when Bill asks. Run the Julia-backed test for bug 3 once ConScape loads.
- **Waiting on.** Bill's decisions: (1) restore the missing Julia `fzf` artifact (a download) so ConScape loads, the bug 3 integration test can run, and the vignettes can show real maps; (2) provenance of the example rasters (no `@source`); (3) the `theta` default mismatch (`run_conscape()` 0.01, `tile_design()` 0.1); (4) whether `window_design()` should align explicit `centersize` and `buffer` to `landmark` (bug 4, documented only).

## Key files
| File | What it is |
|---|---|
| `vignettes/v01-getting-started.Rmd` | 01. Getting started: install, workflow, live `conscape_prep()` on a 40 by 40 crop. |
| `vignettes/v02-tile-design.Rmd` | 02. Tile design: calibration, `window_design()`, scenarios, efficiency assessment. |
| `vignettes/v03-validation-performance.Rmd` | 03. Validation and scaling: recorded agreement, timing, and benchmark tables; parallel runs; troubleshooting; disabled dev backend. |
| `vignettes/v04-sensitivity.Rmd` | 04. Sensitivity, elasticity, and criticality. |
| `R/doc_glossary.R` | Source of `?"ConScapeRtools-glossary"`. |
| `README.md` | New README in the multiScaleR layout. |
| `inst/extdata/validation/` | Recorded calibration, agreement, timing, and Julia benchmark tables read by v01 to v03 (recorded 2026-10-08 with ConScapeRtools 0.4.31, Julia 1.12.6, ConScape 0.3.0). |
| `tests/testthat/test-package-metadata.R` | Checks the v03 section titles, dev-backend notes, and chunk labels. |
| `R/make_tiles.R` | Holds `cells_from_distance()`, the shared distance-to-cell conversion (bug 1 fix). |
| `inst/extdata/conscape.jl` | Per-tile Julia solver; `has_targets()` decides when a tile is skipped (bug 3 fix). |

## Decisions
| ID | Date | Decision | Alternatives considered | Why | Decided by |
|---|---|---|---|---|---|
| D-001 | 2026-12-24 | Replace `ConScapeRtools_Guide.Rmd` and `Tiled_ConScape_Validation_and_Performance.Rmd` with numbered vignettes `v01` to `v04`, using the multiScaleR setup chunk, "How to read" blocks, and closing Quick reference, function table, and Where to go next sections. | Keep and restyle the two long vignettes. | Bill asked that documentation align with multiScaleR and terradish "vignette styles, content, and progression". | Bill (request); structure by Claude, not yet confirmed |
| D-002 | 2026-12-24 | Show Julia steps with `eval = FALSE` and read recorded outputs from `inst/extdata/validation`. | Live Julia chunks. | ConScape will not load on this machine (missing `fzf` artifact), and CRAN builds have no Julia. | Claude, not yet confirmed |
| D-003 | 2026-12-24 | Report confirmed code bugs without fixing them. | Fix them in this branch. | AGENTS.md forbids silent changes to numerical behavior; the request was a review. | Claude, not yet confirmed |
| D-004 | 2026-12-24 | Rebuild `inst/WORDLIST` with `spelling::update_wordlist()`, which removed words that now appear only in code. | Append new words only. | Keeps the list to words that are actually flagged. | Claude, not yet confirmed |
| D-005 | 2026-12-24 | Fix confirmed bugs 1 to 3 on `docs-house-style`, in the same uncommitted batch as the documentation. Supersedes D-003. Bug 4 stays documented only. | Fix later on a separate branch. | Bill: "Fix them here". | Bill |
| D-006 | 2026-12-24 | Convert distances to cells with `cells_from_distance()`, a `ceiling()` that first subtracts a tolerance of `sqrt(.Machine$double.eps)` cells. | `ceiling(round(x / res, 8))`, the fix proposed in the review entry. | Absorbs floating-point error at exact multiples, rounds genuine partial cells up as before, and changes only distances within about 1.5e-8 cells above a whole number. | Claude, not yet confirmed |
| D-007 | 2026-12-24 | Write untiled `run_conscape()` results to a session temporary GeoTIFF (FLT8S). | `terra::toMemory()`. | `toMemory()` needs terra 1.8-5 or later and DESCRIPTION sets no terra minimum. The GeoTIFF matches what `mosaic_conscape()` already returns. | Claude, not yet confirmed |
| D-008 | 2026-12-24 | Skip a tile whose positive targets all sit on pruned cells, with empty outputs and status `skipped_empty_targets`, as for a tile without targets. | Keep the error with a clearer message. Warn and skip. | Those targets cannot be reached in an untiled run either, so the tile adds nothing and summed tiles still match the untiled run. The error stopped serial runs and blocked automatic mosaics. An untiled run in this situation returns all-`NA` layers, as an untiled run without targets already did. | Claude, not yet confirmed |

## Session entries

### 2026-12-24  Package review and documentation overhaul
- **Did.** Reviewed package logic and recent updates with two review agents plus spot checks. Rewrote all roxygen pages in the r-doc-style house style and added the glossary topic. Wrote vignettes v01 to v04, removed the two old vignettes, added `README.md`, refreshed `inst/WORDLIST`, pointed the metadata test at v03, and drafted the 0.4.35 NEWS entry and version bump.
- **Results.** Corrected doc errors: reassembled maps are `NA` (not 0) outside the mask; `NA_val` has no effect; `stop_julia = TRUE` stops any running Julia session; failed tiles stop serial and R-parallel runs but are recorded by threaded and distributed runs; tiled sensitivity takes each cell from the tile whose center contains it (not an average of overlapping tiles). Verified in source: `terra` reads ASCII tiles as single precision (explains the 1e-7 center-mode differences in `agreement-buffer-20.csv`); sensitivity uses `alpha = 1/distance_scale`, so for an untiled run with `landmark = 1L` the `"sum"` measure equals the sum of `fcon`; ConScape builds affinity edges from the cell they lead into (`TargetWeight`).
- **Checks.** `devtools::test()`: 616 passed, 0 failed, 10 skipped (need `RUN_CONSCAPERTOOLS_INTEGRATION=true` and Julia). `devtools::check(args = "--no-manual")`, vignettes rebuilt with pandoc 3.10: 0 errors, 0 warnings, 1 note for `PROJECT_RECORD.md`; added `^PROJECT_RECORD\.md$` to `.Rbuildignore` and confirmed with `R CMD build` that the file is excluded. Full check not rerun after that fix.
- **Confirmed code bugs, not fixed.**
  1. Floating-point rounding adds a cell to tile widths at some resolutions: `ceiling(tile_d / resx)` with `tile_d` a multiple of `resx`. At `res = 463.312716528`, `tile_dimensions(res, 20 * res, 10 * res, 10L)` returns 30 and 20 cells instead of 20 and 10. Sites: `R/make_tiles.R:129,137`, `R/tile_design.R:340,352`, `R/window_design.R:198-199`. Proposed fix: `ceiling(round(x / resx, 8))` plus a regression test at 463.31 m.
  2. Untiled results stay file-backed in `out_dir` when `tile_trim = 0`, so a second run with the same `out_dir` deletes them. Proposed fix: write to a session temporary GeoTIFF, as `mosaic_conscape()` does.
  3. A tile whose positive-quality targets all have affinity 0 throws instead of being skipped (`inst/extdata/conscape.jl:475-487`).
  4. `window_design()` with explicit `centersize` and `buffer` skips landmark alignment; `tests/testthat/test-window-design.R:27-43` locks this in. Documented, behavior unchanged.
- **Documented only.** `max_tile_cells` is not a strict maximum; lon/lat rasters are accepted by `conscape_prep()` and `window_design()`; per-tile pruning can stop tiled runs; `clear_dir = TRUE` deletes anything in an unprotected folder; folder inputs to `run_conscape()` are mean-mosaicked with no mask.
- **Did not work.** ConScape fails to load in Julia here because the `fzf` artifact is missing; restoring it needs `Pkg.instantiate` (a download, not done). In Git Bash, `sed -i` stripped CRLF line endings from DESCRIPTION; it was rewritten with Python. Use Python or the Edit tool for CRLF files.
- **Literature.** Verified in Consensus: Kivimäki, Van Moorter, and Saerens 2024, Journal of Physics: Complexity, doi:10.1088/2632-072X/ad4841 (cited in v04 and `?conscape_sensitivity`). Also found, not cited: Van Moorter et al. 2026, bioRxiv preprint doi:10.64898/2026.01.05.697654, on sensitivity-based prioritization.
- **Software.** R 4.6.2 (`C:\Program Files\R\R-4.6.2\bin\Rscript.exe`), pandoc 3.10, Julia 1.12.6, spelling package.
- **Files.** New: `vignettes/v01-getting-started.Rmd`, `vignettes/v02-tile-design.Rmd`, `vignettes/v03-validation-performance.Rmd`, `vignettes/v04-sensitivity.Rmd`, `R/doc_glossary.R`, `man/ConScapeRtools-glossary.Rd`, `README.md`, `PROJECT_RECORD.md`. Removed: `vignettes/ConScapeRtools_Guide.Rmd`, `vignettes/Tiled_ConScape_Validation_and_Performance.Rmd`. Changed: every file in `R/` with roxygen, `man/`, `NEWS`, `DESCRIPTION`, `.Rbuildignore`, `inst/WORDLIST`, `tests/testthat/test-package-metadata.R`.
- **Open.** `cran-comments.md` still describes the 0.4.33 check. `inst/COPYRIGHTS` names 0.4.32 as the attribution release (left as is).

### 2026-12-24  Fixes for confirmed bugs 1 to 3
- **Did.** Bill asked to fix the three bugs (D-005).
  1. Added `cells_from_distance()` to `R/make_tiles.R` and used it for every distance-to-cell conversion: `tile_dimensions()` in `R/make_tiles.R`, the map-unit branch of `R/window_design.R`, and the calibration size, trim, and tile width in `R/tile_design.R` (D-006).
  2. The untiled branch of `run_conscape()` (`R/run_conscape.R`) writes its result with `terra::writeRaster()` to `tempfile("conscape-untiled-result-", fileext = ".tif")`, so it no longer points into `out_dir` (D-007). Added this to `@return`.
  3. In `inst/extdata/conscape.jl`, `has_targets()` now counts only targets on retained nodes, `any(i -> x[i] > 0.0, retained_nodes)` with `retained_nodes = g.id_to_grid_coordinate_list`, in place of the `nnz()` count over the whole grid (D-008). Described the skip in "Checks before and after a run" in `?run_conscape`.
  4. Added one NEWS 0.4.35 bullet per fix.
- **Results.**
  - Bug 1 at `res = 463.312716528`, before the fix: `tile_dimensions()` gave 30 and 20 cells (expected 20 and 10); `window_design()` gave 21 and 11 with map units and 30 and 20 with `tile_d`; `conscape_prep()` gave centersize 30, buffer 20, and 4 tiles (expected 20, 10, and 9). After the fix, all match the expected values.
  - Bug 2: with terra 1.9.50, `crop()` to an identical extent keeps the `.asc` file as the source, which is the default `tile_trim = 0` case. The new test fails on a copy of the package without the fix and passes with it.
  - Bug 3: the ConScape 0.3.0 source shows that `largest_subgraph()` keeps the full target matrix and that `_targetidx()` intersects stored targets with retained nodes. Over 5,000 random sparse grids with random pruning (plain Julia with SparseArrays), the new check matched ConScape's target set every time and the old check disagreed 976 times. `Meta.parseall` found no parse errors in the edited `conscape.jl`. `conscape_prep()` writes a center-mode tile whenever a center cell has positive target quality, whatever its affinity, so these tiles do reach Julia.
- **Tests added.** `test-tiling-helpers.R`, `test-window-design.R`, `test-conscape-prep.R`, `test-tile-design.R`: widths at `res = 463.312716528`. `test-run-conscape.R`: "untiled results do not depend on files in out_dir". `test-julia-audit.R`: a static guard on the new check (always runs) and a Julia-backed tiled-versus-untiled run with one zero-affinity target tile (runs only with `RUN_CONSCAPERTOOLS_INTEGRATION=true` and `CONSCAPERTOOLS_JL_HOME`).
- **Checks.** Targeted runs: tiling, window, prep, and tile-design tests 167 passed, 0 failed; `test-run-conscape.R` 22 tests, 0 failed; `test-julia-audit.R` static guard passed, Julia tests skipped. Final runs: `devtools::document()` rewrote only `man/run_conscape.Rd`. `devtools::test()`: 646 expectations passed, 0 failed, 11 tests skipped (Julia integration, including the new bug 3 test), no warnings. `devtools::check(args = "--no-manual")` with vignettes rebuilt: 0 errors, 0 warnings, 0 notes (2 min 14 s). This full check also covers the `.Rbuildignore` fix from the documentation entry.
- **Not verified.** The Julia-backed test for bug 3 cannot run here because ConScape does not load (missing `fzf` artifact).
- **Committed.** Bill: "Commit the working tree changes with a sensible message." One commit on `docs-house-style` for the documentation and the fixes, version 0.4.35, including this record. Not pushed.
- **Files.** Changed: `R/make_tiles.R`, `R/window_design.R`, `R/tile_design.R`, `R/run_conscape.R`, `inst/extdata/conscape.jl`, `NEWS`, the five test files above, and `man/run_conscape.Rd` after `devtools::document()`.
