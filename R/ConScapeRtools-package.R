#' ConScapeRtools: Tiled ConScape Workflows from R
#'
#' @description
#' ConScape is a Julia library that measures how well a landscape connects
#' habitat for a moving organism. It weights every pair of raster cells by
#' their habitat quality and by how easily an animal can travel between them,
#' using the randomized shortest-path (RSP) movement model. That model spans the
#' range from a purely random walk to strict least-cost movement. ConScapeRtools
#' runs these calculations from R. Because the cost of an RSP analysis grows
#' quickly with the number of raster cells, the package splits a large
#' landscape into overlapping tiles, runs ConScape on each tile, and combines
#' the tile outputs into continuous rasters. It also helps you choose tile
#' sizes, check the tiled answer against an untiled run, and map how sensitive
#' connectivity is to local change.
#'
#' @details
#' # Start here
#'
#' Work through `vignette("v01-getting-started", package = "ConScapeRtools")`
#' first. It sets up Julia, runs one complete analysis on the bundled example
#' rasters, and shows how to read each output. Then turn to the vignette for
#' your next question:
#'
#' * `vignette("v02-tile-design", package = "ConScapeRtools")` chooses the
#'   movement, decay, and tile parameters.
#' * `vignette("v03-validation-performance", package = "ConScapeRtools")`
#'   checks tiled results against an untiled reference and covers parallel
#'   runs on large landscapes.
#' * `vignette("v04-sensitivity", package = "ConScapeRtools")` maps
#'   sensitivity, elasticity, and criticality.
#'
#' [ConScapeRtools-glossary] defines the terms used throughout the help pages
#' and vignettes.
#'
#' # The basic workflow
#'
#' | Step | Functions |
#' |:-----|:----------|
#' | 1. Start Julia and confirm ConScape loads | [conscape_julia_start()], [conscape_julia_status()] |
#' | 2. Calibrate distance decay and tile sizes | [tile_design()] |
#' | 3. Compare alternative tile sizes | [window_design()], [window_design_scenarios()], [conscape_efficiency_assessment()] |
#' | 4. Write matched tiles | [conscape_prep()] |
#' | 5. Run ConScape and mosaic the tiles | [run_conscape()], [mosaic_conscape()] |
#' | 6. Read and map the results | `print()`, `summary()`, and `plot()` methods ([conscape_s3_methods]) |
#'
#' # Sensitivity and criticality
#'
#' [conscape_sensitivity()] describes the sensitivity or elasticity surfaces
#' that [run_conscape()] should add to a run. These outputs need a ConScape
#' build that is not yet a registered release. Install it once with
#' [conscape_sensitivity_setup()]. Criticality, the loss of connected habitat
#' when a cell is removed, is requested through the `metrics` argument of
#' [run_conscape()].
#'
#' # Reference topics
#'
#' | Topic | What it covers |
#' |:------|:---------------|
#' | [ConScapeRtools-glossary] | Plain-language definitions of the terms used in the documentation |
#' | [conscape_api_slots()] | How the R arguments map to ConScape slots and functions |
#' | [conscape-julia] | Starting, reusing, and stopping Julia, plus the opt-in installation helpers |
#' | [conscape_s3_methods] | Printing, summarizing, and plotting design, prep, result, and sensitivity objects |
#' | [plot.ConScapeResults()] | Mapping the raster layers returned by [run_conscape()] |
#' | [suitability.asc], [affinity.asc], [patches.shp] | The example data installed with the package |
#'
#' # External software
#'
#' Julia (version 1.10 or later) and the Julia package ConScape.jl (version
#' 0.3.0 or later) are separate installations. Analysis functions never
#' install or update Julia packages. Installation happens only when you call a
#' setup helper or pass `install_libraries = TRUE` to [conscape_julia_start()].
#'
#' # Experimental tools
#'
#' The ConScape development backend, `run_conscape(backend = "conscape_dev")`,
#' is disabled in this release because the audited upstream revision fails.
#' It stops before Julia starts or any output is removed. Its arguments and
#' [conscape_dev_backend_setup()] remain available for a future repair.
#'
#' # License and attribution
#'
#' The package is distributed under GPL-2. Its optimized Julia metric helpers
#' adapt numerical routines written by the ConScape.jl contributors. The
#' installed `COPYRIGHTS` file records the upstream source versions and
#' modifications and preserves the original MIT notice for preexisting
#' ConScapeRtools code. Locate it with
#' `system.file("COPYRIGHTS", package = "ConScapeRtools")`.
#'
#' # Citation
#'
#' Run `citation("ConScapeRtools")` to cite this package. Cite Van Moorter et
#' al. (2023) for the ConScape library and Van Moorter et al. (2021) for the
#' connectivity framework it implements.
#'
#' @references
#' Van Moorter, B., Kivimäki, I., Noack, A., Devooght, R., Panzacchi, M.,
#' Hall, K. R., Leleux, P., and Saerens, M. (2023). Accelerating advances in
#' landscape connectivity modelling with the ConScape library. *Methods in
#' Ecology and Evolution*, 14, 133-145. \doi{10.1111/2041-210X.13850}
#'
#' Van Moorter, B., Kivimäki, I., Panzacchi, M., and Saerens, M. (2021).
#' Defining and quantifying effective connectivity of landscapes for species'
#' movements. *Ecography*. \doi{10.1111/ecog.05351}
#'
#' @examples
#' # Translate a 5,400 m tile with a 1,350 m buffer into raster cells for the
#' # bundled 270 m example landscape. This step does not need Julia.
#' habitat <- terra::rast(system.file("extdata", "suitability.asc",
#'                                    package = "ConScapeRtools"))
#' wd <- window_design(habitat, tile_d = 5400, tile_trim = 1350, landmark = 5L)
#' wd   # 20-cell centers with 5-cell buffers
#'
#' @name ConScapeRtools-package
#' @aliases ConScapeRtools
#' @keywords internal
"_PACKAGE"
