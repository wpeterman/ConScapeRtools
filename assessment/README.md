# ConScapeRtools assessment

December 22, 2026 · Package 0.4.34 · Baseline 0.4.33 (`008f903`) · Windows

## What I would use for an analysis

Use the classic backend for connected habitat and node betweenness. Run an untiled reference on a representative crop with `landmark = 1L`. For large landscapes, start with center targets, keep the entire buffer in the sum, and increase the buffer until the errors in the actual study areas are acceptable. Pass the prep object to the runner. Passing just three directories loses the information that identifies center targets.

The largest tested efficiency gains came from eliminating repeated polygon construction, reducing temporary raster files and reusing dense arrays in the Julia solver. On an 80 × 80 graph with all 6,400 targets, the median time for graph construction and the default solve fell **17% to 25%** across two benchmark runs. The measured peak working set fell about **8% to 9%**. Most of the allocation savings come from reusing storage repeatedly within a solve.

**The most consequential finding concerns optional analytical sensitivity.** Some combinations can produce plausible surfaces that disagree with finite differences. The revised runner rejects those settings before clearing the output directory. For existing analyses, check the connectivity function, cost transformation, perturbation direction and diagonal against the [sensitivity findings](#sensitivity-findings). The default expected-cost, negative-log, sum calculation passed the numerical comparison on the audit graph.

## Scope and reference implementations

I reviewed the 14 exports, 19 registered S3 methods, supporting R functions, Julia execution and numerical helpers, tests, examples and vignettes. The baseline is the repository version before this review. The numerical reference is [ConScape.jl](https://github.com/ConScape/ConScape.jl) itself. R and Julia test results below distinguish unchanged behavior from corrections.

| Julia environment | Source tested | What it establishes |
|---|---|---|
| Registered ConScape 0.3.0 | [General registry](https://github.com/JuliaRegistries/General/blob/master/C/ConScape/Versions.toml), tree `b0d387e05e5135e7375e33718cdcb466117c7bee` | Grid construction, proximity, raster metrics, criticality and classic execution |
| [Sensitivity branch](https://github.com/ConScape/ConScape.jl/blob/sensitivity/src/gridrsp.jl) reporting 0.3.0 | Installed source tree `1534b7983fcf3f52d1e84e2d148625342842d614` | Optional analytical and simulation derivatives, including order and sparsity checks |
| Development backend | Repository pin `9aa05cc0b0c22b9d815d3051925010a2344eada0` | The package deliberately stops before execution because of a previously documented upstream solve failure. I tested the guard and left the backend disabled. I did not revalidate the upstream failure. |

The public source links identify the relevant functions. Branches can change. The two installed trees above identify the actual code tested. Both report 0.3.0, so a version string alone is insufficient. I used separate temporary Julia projects and an artifact cache because the default environment lacked a required binary artifact. I left the default Julia environment unchanged. This assessment does not establish that the default environment can start ConScape.

## Function review

| Function | Logic and assessment |
|---|---|
| [`conscape_api_slots()`](../R/conscape_api.R) | Maps R arguments to Julia slots. Updated the descriptions of graph construction, landmark sums and blocked calculations. This is a static crosswalk. Installed capabilities must still be checked at runtime. |
| [`tile_design()`](../R/tile_design.R) | Calibrates a single central target on a homogeneous grid using observed maxima, expected cost and negative-log costs. Computes the scale as `-cost / log(threshold)` at a sampled cell nearest `max_d`. The trim search looks beyond all sampled exceedances. Planning now uses alignment arithmetic without polygons. Calibration is a starting point for heterogeneous maps. |
| [`window_design()`](../R/window_design.R) | Converts units and exposes starts, alignment and prep arguments. Explicit cell dimensions can be unaligned until prep. Its historical window count excludes edge margins for the experimental workflow. Kept that meaning. Large window counts now avoid 32-bit overflow. |
| [`window_design_scenarios()`](../R/window_design_scenarios.R) | Counts padded classic tiles as `ceiling(ncol / center) * ceiling(nrow / center)` before empty centers are dropped. Recovered raster dimensions from both design classes when the raster is omitted. The old extrapolation from interior windows could predict zero work for a real tiling job. Checks aligned sizes before integer conversion. |
| [`conscape_prep()`](../R/conscape_prep.R) | Validates square, aligned, single-layer grids, thresholds targets, creates the mask and writes matched triplets. Default auto mode resolves to center targets. Vectorized polygon creation preserves column-major tile IDs and clipped edge rings. Counts for small in-memory tiles use one value extraction. Larger or file-backed inputs retain block processing. |
| [`conscape_efficiency_assessment()`](../R/efficiency_assessment.R) | Compares written tiles using positive movement cells times eligible target counts. Useful for comparing coverage and target duplication. Actual graph pruning, landmark placement, sparse factorization, process startup and disk costs can change the ranking. |
| [`run_conscape()`](../R/run_conscape.R) | Normalizes aliases, validates inputs, dispatches Julia, checks outputs and chooses reducers. Added a comparison against prep's recorded written filenames to detect loss of all three files for one tile. Explicit failed jobs now override apparent file completeness. Automatic mosaicking stops on failure. With `mosaic = FALSE`, inspect the warning and diagnostics. |
| [`mosaic_conscape()`](../R/mosaic_conscape.R) | Sum keeps all buffered contributions. Mean trims first and combines sums and valid counts, so unequal group sizes do not bias the result. Merge uses precedence and is order-sensitive. Small groups can avoid intermediate per-tile files. Recursive reductions and final rasters remain disk-backed doubles. |
| [`conscape_sensitivity()`](../R/conscape_api.R) | Describes perturbation directions, scaling, summary and method. Cross-argument checks happen in the runner where cost, connectivity and theta are known. No automatic switch to a different estimator. |
| [`conscape_julia_start()`](../R/jlConnectoR.R) | Starts or reuses Julia and checks required packages. Load failures now preserve the Julia diagnostic. Helper code is compiled once per unchanged source and path in each live process. |
| `conscape_julia_status()` | Tracks the session started through this package. A true value does not independently verify health, active project, worker count or installed functions. |
| `conscape_julia_stop()` | Releases the connector and clears the package flag. Keep a session across compatible repeated runs with `stop_julia = FALSE`, then stop it explicitly. Restart after changing threads or project. |
| `conscape_sensitivity_setup()` | Explicitly prepares a build with optional sensitivity functions. Use a separate Julia project and save its manifest. Registered 0.3.0 already supplies quality-weighted node betweenness and criticality. |
| `conscape_dev_backend_setup()` | Can prepare an isolated development project. The run guard still applies. Installing it does not make the experimental solver usable in this release. |

### Supporting logic

* The [S3 summaries and print methods](../R/s3_methods.R) cover design, window design, prep, results and sensitivity, with one additional scenario printer. The three plot methods cover design, prep and [result layers](../R/plot_conscape.R). Corrected the count of skipped tiles using the original write decisions and labeled the decay scale in cost units. Plotting a results shell from a non-mosaicked tile run requires first assembling a raster.
* [Input checks](../R/input_validation.R) protect working roots and source locations. Prep and run cleanup now use literal paths so a name such as `tiles[1]` cannot select a sibling named `tiles1`. Keep dedicated run directories. The runner defaults to `clear_dir = TRUE`. Checks before cleanup do not provide rollback for a later solver or disk failure.
* The active writer is [`tile_rast_triplets()`](../R/tile_triplets.R). It computes one buffered extent at a time, keeps sources and movement in the buffer, and restricts targets in center mode. The older single-raster writer and index-based validation helpers are separate maintenance paths. Prefer the triplet writer and its diagnostics when adding features.
* The [output checks](../R/output_validation.R) and batch diagnostics catch missing files and logged failures. Counts alone cannot prove every file is readable, spatially correct and finite. Full validation of arbitrary external directories would also need an authoritative list of expected tile IDs.
* The internal R-to-Julia wrappers support calibration and lower-level conversions. The main runner uses the Julia raster driver. These paths should share regression tests for transformations and coordinate order. Only use trusted custom Julia expressions because they execute code.

## How the R calculations map to ConScape

The classic driver uses ConScape's [raster graph builder](https://github.com/ConScape/ConScape.jl/blob/main/src/utils.jl) with its default eight neighbors and destination-cell weighting. Diagonal edge affinity is divided by the square root of two. Even with a single raster, reverse directions can have different weights. Missing movement cells are excluded and missing qualities become zero. The [Grid constructor](https://github.com/ConScape/ConScape.jl/blob/main/src/grid.jl) retains the largest strongly connected component. The wrapper stops if pruning discards positive-quality cells with positive movement. Confirm that a zero affinity really means a barrier in the application.

The cost transformation is applied to edge weights. The five named choices are negative log, reciprocal, odds against, odds for and negative exponential. Check their domains before fitting. For example, values above one yield negative costs under negative log, and odds for has a pole at one. No automatic clipping or rescaling was added. A change to that relationship would change the scientific model.

For connected habitat, a retained source cell receives its quality times the sum of each target's quality times proximity. For a distance `D`, this package uses `exp(-D / distance_scale)`. Survival probability and power mean are already proximities. Quality-weighted betweenness uses quality weights without the extra proximity factor. Connectivity-weighted betweenness includes that factor. See the [upstream metric definitions](https://github.com/ConScape/ConScape.jl/blob/main/src/gridrsp.jl) and [RSP calculations](https://github.com/ConScape/ConScape.jl/blob/main/src/randomizedshortestpath.jl).

| Request | Revised calculation | Main limitation |
|---|---|---|
| Expected cost, free energy, survival probability or power mean with connected habitat and either or both node betweenness measures | Factor `I - W` once per graph. Reuse three dense work arrays for forward and transposed solves in blocks of at most 128 targets. Each block uses the entire retained graph. | Large graphs still require a sparse LU factorization. Summation order can change the last digits. |
| Quality-weighted betweenness alone | Same blocked solve, skipping the proximity computation | A small fundamental-matrix entry can still cause overflow or underflow. |
| Least-cost connected habitat alone | ConScape's direct `Grid` path avoids the RSP fundamental matrix. | Least-cost routing still has its own graph and distance costs. Joint least-cost runs with other surfaces can construct a full `GridRSP`. |
| Criticality | ConScape's removal calculation with expected cost. On padded or masked grids, total connected habitat is summed only at retained nodes. This prevents missing padding from making every removal effect missing. | One perturbation per target can be very expensive. Upstream can warn about tiny fundamental-matrix entries during removals. Verify finite outputs and spatial patterns. |
| Sensitivity, including runs combined with base metrics | Full `GridRSP` and the optional branch. Analytical quality and eigenanalysis retain zero-quality columns when necessary. | A square matrix of 50,000 nodes alone needs 20 GB in doubles. Workspaces add to this. Prefer a small untiled reference first. |

The graph is now reused after changing landmark targets. The implementation calls ConScape's neighborhood summation with the same even and odd block placement and skips unused node searches. Partial terminal blocks and masked landmarks can lose reachable target mass. The existing warning and complete-loss check remain important. `landmark = 1L` removes this particular approximation.

The default of `theta = 0.1` in `tile_design()` differs from `0.01` in `run_conscape()`. Pass the calibrated `theta`, `distance_scale` and `landmark` together. An idealized calibration at one central cell cannot establish a universal movement distance or an acceptable numerical error for a particular study. The direct runner also defaults to `landmark = 10L`, which is already a coarse approximation.

## Sensitivity findings

[The diagnostic](sensitivity.jl) runs both upstream methods on fresh graphs with identical inputs. It uses a seeded 3 × 4 heterogeneous grid, identical source and target qualities, raw derivatives, exponential rate 1/3 and the branch's forward perturbation of 1e-6. Each row in [the 45 comparisons](sensitivity.csv) reports the largest absolute difference divided by the largest absolute simulated derivative. When the simulated derivative is identically zero, a nonzero discrepancy is recorded as infinity. This checks agreement between two implementations. It does not independently establish the biological meaning or precision of either implementation.

| Setting | Observed relative maximum difference | Consequence |
|---|---:|---|
| Expected cost, negative-log costs, default diagonal, sum, all five directions | At most 1.82e-6 | Default spec remains available. |
| Same, with eigenanalysis | At most 2.13e-6 | Passed this small dense test. Eigenanalysis is global and can be sensitive to the spectrum. |
| Quality, all five connectivity functions, default diagonal and negative-log costs | At most 5.77e-7 | Retain analytical quality. Upstream analytical survival probability requires theta 1. |
| Free energy, four movement or cost directions, theta 0.1 | 0.969 to 5.21 | Use simulation. |
| Power mean, same directions, theta 0.1 | 0.767 to 40.51 | Use simulation. At theta 1 both power mean and survival agreed within 1.44e-6. |
| Least cost, same directions, theta 0.1 | 0.964 to 1.30 for cost and linked cases. Affinity alone had a zero reference and nonzero analytical result. | Use simulation and check for ties or route switching before interpreting a derivative. |
| Expected cost, inverse costs, reverse link `C&A=f(C)` | 27.89 | Use simulation. The forward link agreed within 4.09e-6. |
| Expected cost, quality, diagonal set to zero | 0.553 | Use simulation for changed diagonals in quality or eigenanalysis. |

The [branch's derivative dispatch](https://github.com/ConScape/ConScape.jl/blob/sensitivity/src/gridrsp.jl) routes non-expected-cost movement derivatives through the same power-mean routine. It passes the fundamental matrix as a mutable work array. Even at theta 1, where individual derivatives agreed, the matrix changed. The runner now protects it when a subsequent direction still needs it. Forward and reversed requests for affinity, cost and quality agreed with each other and with simulation on the integration fixture.

The same code omits the diagonal override from the analytical quality calculation and its eigenvector computation. For reverse inverse costs it evaluates the inverse derivative at the affinity. These findings motivate explicit guards. Linked perturbations also need the cost function metadata that a custom matrix loses. The odds transforms in the tested [Grid implementation](https://github.com/ConScape/ConScape.jl/blob/sensitivity/src/grid.jl) do not undo each other, so the reverse linked case is excluded for both methods. Reassess these restrictions against any updated branch.

For a supported finite-difference fallback, request `conscape_sensitivity(wrt = "C&A=f(C)", method = "simulation")` with named inverse costs. Simulation can rebuild a graph for every perturbed edge. Test on a small crop before scaling up. Both methods require equal source and target values at retained nodes, including after thresholding. The tiled workflow requires full targets and normally `landmark = 1L`. A tile-local derivative or criticality estimate is a different quantity from the global perturbation effect until agreement has been demonstrated.

## Performance measurements

The [R driver](benchmark.R) compares the baseline and current source in alternating order after warm-up. It requires identical design results, polygon coordinates and metadata, tile diagnostics and ASCII text, plus equal geometry and identical values for each mosaic method. It uses a 993 × 1,021 grid for planning and polygons, then a 153 × 155 raster with missing targets, 40-cell centers, 8-cell buffers, landmark 1 and four files per reduction group. The mosaic timings use the same movement tile files in both versions, without a final mask. The integration tests exercise masking.

| R operation | Baseline median, s | Revised median, s | Interpretation |
|---|---:|---:|---|
| Plan 1,024 tiles | 2.45 | Below timer resolution | No polygon creation. Two of three measured times rounded to zero. |
| Build 1,024 polygon rings | 2.42 | 0.02 | One vector construction for the grid |
| Prepare 16 triplets | 2.81 | 1.80 | 36% lower elapsed time |
| Sum 16 tiles | 0.74 | 0.58 | 22% lower |
| Mean 16 tiles | 1.24 | 0.83 | 33% lower |
| Merge 16 tiles | 0.32 | 0.34 | No demonstrated benefit |

These are three-trial medians from the [final R run](r-timings.csv). In an [earlier run](r-timings-first.csv) under heavier load, preparation took 4.47 and 2.47 seconds and sum took 1.50 and 0.95 seconds. The two runs illustrate how machine load and filesystem activity affect comparisons. The small-group cutoff is 1,048,576 input cells, about 8 MiB for one set of double values. Mean also needs validity counts. This cutoff does not bound total process memory.

The [Julia driver](benchmark.jl) checks numerical agreement before timing three warmed trials in alternating order. It uses one Julia thread, one BLAS thread, seed 2718, theta 0.1, distance scale 10, negative-log costs and asymmetric source and target qualities. Calculations start with the same graph. The landmark comparison includes the baseline's second graph construction. Startup, compilation, ASCII transfer and mosaicking are excluded. See [raw timings and differences](julia-timings.csv).

| Julia operation | Time before → after, s | Allocated before → after, MB | Largest absolute output difference |
|---|---:|---:|---:|
| Default pair, 40 × 40, 1,600 targets | 0.323 → 0.283 | 169.25 → 10.29 | 0 |
| Default pair, 80 × 80, 339 targets | 0.368 → 0.351 | 157.77 → 38.57 | 0 |
| Free energy pair, 40 × 40 | 0.297 → 0.200 | 235.59 → 10.29 | 1.99e-13 |
| Quality-weighted betweenness, 40 × 40 | 0.261 → 0.225 | 152.66 → 10.05 | 2.04e-10 |
| Landmark width 4, 160 × 160 | 0.0216 → 0.00138 | 36.16 → 1.27 | 0 |

The baseline already blocked the default pair. Its main avoidable cost was creating fresh matrices in each iteration. For the revised blocked path, the three reusable double arrays together occupy `24 * retained_nodes * min(128, targets)` bytes. At 6,400 nodes with at least 128 targets this is about 19.7 MB, before the graph, LU factors, auxiliary vectors, runtime and output arrays. A single dense 6,400 × 6,400 matrix would occupy 327.68 MB. These are storage calculations, distinct from the cumulative allocations reported by Julia.

A separate [dense 80 × 80 benchmark](dense-80.csv) included graph construction. Three repetitions ran in each fresh Julia process after a small warm-up. The two output sums agreed in every repetition. Median time fell from 14.77 to 11.06 s and median cumulative allocations from 2,660.07 to 58.15 MB. Windows peak working set, sampled every 100 ms across each whole process, fell from 998.83 to 920.41 MB. Cumulative allocation fell 97.8%, while process peak fell 7.9%. The latter includes startup and compilation. A [second run on the final source](dense-80-repeat.csv) took 8.14 and 6.76 s with process peaks of 990.41 and 901.94 MB, respectively. Both output sums again agreed. The observed time reductions were 25.1% and 17.0%, with respective peak reductions of 7.9% and 8.9%. The benchmark was sequential, baseline first, and subject to changing system load. Neither percentage range should be applied directly to a many-worker production run.

## What tiling changes

Blocking target columns keeps the same graph. Tiling changes the graph and can change the answer. Center-mode contributions partition target cells. Trimming before summing would lose contributions from sources and paths outside each center. Full mode keeps buffered targets and trims before mean reduction. It estimates a local result. A standalone mask with zeros multiplies those cells by zero. The automated prep workflow converts excluded mask cells to missing values once before mosaicking.

On the 40 × 40 full-coverage check with 20-cell centers and buffers, landmark 5, theta 0.15 and distance scale 150, full-mode results matched the reference exactly. Center-mode maximum absolute differences were 0.000214 for betweenness and 0.00000286 for connected habitat. Every buffer included the whole landscape, so this primarily checks assembly, weighting and serialization.

The more informative [80 × 80 crop](tile-convergence.csv) used 20-cell centers, landmark 1, theta 0.1 and distance scale 20. Each entry below is the largest absolute difference across 6,400 cells, in that layer's own units.

| Buffer, cells | Center sum, betweenness | Full mean, betweenness | Center sum, habitat | Full mean, habitat |
|---:|---:|---:|---:|---:|
| 5 | 343.267 | 320.972 | 7.5705 | 6.4608 |
| 10 | 190.727 | 160.084 | 3.5512 | 3.1702 |
| 20 | 40.581 | 24.776 | 0.5751 | 0.5865 |
| 40 | 1.741 | 0.973 | 0.0241 | 0.0245 |

At buffer 20 the center betweenness correlation was 0.9991 despite a maximum difference of 40.581. Full mean had smaller maximum betweenness error at each tested width, while the ranking for connected habitat changed. This example gives no universal winner or universal buffer. Compare maps of absolute error, changes in important corridors and the stability of the actual decision statistic on each study landscape.

In the separate 40 × 40 sensitivity convergence test with 20-cell centers, landmark 1, theta 0.1 and distance scale 3.8, maximum absolute errors at buffers 5, 10 and 20 were 0.056003, 0.001563 and 0 for quality elasticity. They were 0.035613, 0.005023 and 0 for linked affinity-to-cost elasticity. The widest buffer again covered the entire test landscape.

## Validation and limits

* R 4.6.2, terra 1.9.50, JuliaConnectoR 1.1.6, testthat 3.3.2, devtools 2.5.2, roxygen2 8.1.1, Julia 1.12.6 and OpenBLAS on Windows. The machine had an Intel Core i9-13900H and 64 GB RAM. Other workloads were active. The timings are workload examples with three trials per version, without statistical confidence intervals.
* Compared all 14 exported function signatures and all 19 S3 method signatures against the baseline using R's `formals()`. Arguments and defaults matched. No new package dependencies. Roxygen regenerated the help and regrouped the existing namespace imports.
* `devtools::test()` passed 616 expectations without warnings or failures. Ten opt-in tests were skipped in that pass and exercised separately with real Julia. The vignette-enabled `devtools::check(args = "--no-manual", document = FALSE)` after documentation finished with zero errors, warnings and notes. Installed checks skip a source-only vignette check as well.
* The [Julia kernel suite](../tests/julia/audit_kernels.jl) passed 560 assertions. Cases include masked graphs, sparse and dense targets, expected cost at two theta values, two cost transforms, short final target blocks, direct least cost, coarse targets, graph reuse and padded criticality. The extended numerical comparisons check retained values against upstream with relative and absolute tolerances of 1e-10. The benchmark comparisons use Julia array-level approximate equality. This permits small absolute differences at large magnitudes.
* The [classic mode and calibration tests](../tests/testthat/test-julia-audit.R) and [single-tile batch tests](../tests/testthat/test-single-tile-batch.R) passed 39 expectations. They cover serial, Julia threads, Julia distributed workers and R workers, asymmetric qualities and worker handling. The [agreement](../tests/testthat/test-tiled-untiled-agreement.R) and [convergence](../tests/testthat/test-tiled-untiled-convergence.R) tests passed 20. These verify results, without ranking the parallel modes by speed.
* [Real surface tests](../tests/testthat/test-julia-surfaces.R) passed 10 expectations on registered ConScape and 19 on the sensitivity build, including the same 10 base checks. The [sensitivity buffer test](../tests/testthat/test-sensitivity-convergence.R) passed 11 on the final run. An earlier run warned about removal of a temporary connector port file. The sensitivity session also emitted a Julia 1.12 warning about access to the newly defined `Main.conscape` binding. The computations passed, but the bridge should be retested on newer Julia releases.
* This is a Windows assessment of the classic backend and the specified optional branch. It does not benchmark other operating systems, production-scale landscapes, all possible masks or transformations, or the disabled backend. The tests establish specific numerical and software properties. Biological calibration still depends on independent ecological evidence.

## Priorities for the next iteration

1. **Protect numerical compatibility first.** Test both exact Julia trees in continuous integration. Record the loaded tree, method, graph dimensions, retained nodes, number of targets, warnings and execution mode with each run. Parts of the [driver](../inst/extdata/conscape.jl) use internal ConScape functions and positional constructors. Repeat the derivative comparison and kernel suite before accepting an upstream change. The existing workflow exercises real Julia on R release. The optional branch needs its own job.
2. **Validate production output before reuse.** Add a per-job manifest of expected output IDs, geometry and readable data. Preserve the distinction between intentionally empty targets and failed jobs. Stage outputs in a fresh location before replacing valuable prior runs. Worker-only Julia startup and post-read failures can still happen after cleanup.
3. **Measure where production time goes.** Record preparation, per-tile factorization and solves, ASCII transfer and reduction separately. The Julia schedulers use file sizes to prioritize jobs and the R workers use a static split. Compare these with scheduling based on observed graph and target counts. Test one and two workers first with one BLAS thread per worker. Keep concurrency within the measured process memory budget. For repeated short jobs, avoid unnecessary Julia restarts.
4. **Reduce I/O only after a round-trip test.** On larger jobs, compare the current ASCII exchange with a binary raster path on the same masks, coordinates and floating-point values. Any replacement must preserve missing data and orientation, and must justify additional dependencies. The current final temporary GeoTIFF needs to be saved explicitly for use in a later R session.
5. **Consider upstream features separately.** The [graph builder](https://github.com/ConScape/ConScape.jl/blob/main/src/utils.jl) has neighborhood, average-weight and cost-matrix options. Exposing them would change graph semantics and invalidate some calibrations. [Edge betweenness and the leading eigenvalue](https://github.com/ConScape/ConScape.jl/blob/main/src/gridrsp.jl) need edge-indexed or landscape-level outputs. A node raster reducer cannot represent those directly. Evaluate a separate untiled interface before attempting tiled versions.

## Reproduction

From the source checkout, use an empty directory for the extracted baseline. The [R comparison](benchmark.R), [Julia comparison](benchmark.jl), [peak-memory driver](benchmark-peak.ps1) and [derivative diagnostic](sensitivity.jl) write CSV to standard output. Performance scripts require a source checkout. They are excluded from the package tarball.

```powershell
$baseline = Join-Path $env:TEMP ([guid]::NewGuid().ToString())
New-Item -ItemType Directory -Path $baseline | Out-Null
git archive --format=zip -o "$baseline.zip" 008f903
Expand-Archive -LiteralPath "$baseline.zip" -DestinationPath $baseline
Rscript --vanilla assessment/benchmark.R $baseline
# Select a Julia project containing the registered tree identified above.
$env:JULIA_PROJECT = "PATH_TO_REGISTERED_PROJECT"
julia --startup-file=no --threads=1 assessment/benchmark.jl $baseline
./assessment/benchmark-peak.ps1 -Baseline $baseline -Julia (Get-Command julia).Source
# Run the derivative audit in the separate sensitivity project.
julia --startup-file=no --project=PATH_TO_SENSITIVITY_PROJECT assessment/sensitivity.jl
```

For package validation, configure the Julia project before starting R. Use separate sessions for the two Julia builds. The future-worker tests need the current package installed in a library visible to the workers. Use a temporary R library for isolation.

```r
devtools::document()
devtools::test()
devtools::check(args = "--no-manual", document = FALSE)

# Run in a separate development session with the registered Julia tree.
Sys.setenv(RUN_CONSCAPERTOOLS_INTEGRATION = "true", NOT_CRAN = "true",
           CONSCAPERTOOLS_JL_HOME = dirname(Sys.which("julia")))
testthat::test_local(filter = "julia-audit|julia-surfaces|single-tile-batch|tiled-untiled")

# In a fresh R session with the sensitivity tree, enable branch-specific tests.
Sys.setenv(RUN_CONSCAPERTOOLS_INTEGRATION = "true", NOT_CRAN = "true",
           CONSCAPERTOOLS_JL_HOME = dirname(Sys.which("julia")),
           RUN_CONSCAPERTOOLS_SENSITIVITY = "true")
testthat::test_local(filter = "julia-surfaces|sensitivity-convergence")
```
