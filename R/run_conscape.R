#' Run ConScape on tiles or a single raster
#'
#' @description
#' `run_conscape()` runs the Julia library ConScape on every tile prepared by
#' [conscape_prep()], or once on a single untiled landscape. It then
#' reassembles the tile outputs into continuous rasters. Tiles can run one at
#' a time or in parallel, in R or in Julia.
#'
#' The default run returns two maps:
#'
#' * `fcon`, connected habitat: for each cell, its source quality times the
#'   proximity-weighted sum of target quality it can reach. High values mark
#'   habitat that is both good and well connected to other habitat.
#' * `btwn`, betweenness: how much of the movement between all sources and
#'   targets passes through each cell, weighted by source quality, target
#'   quality, and proximity. High values mark corridors and stepping stones.
#'
#' @param conscape_prep Object of class `"ConScapeRtools_prep"` returned by
#'   [conscape_prep()]. It supplies the tile folders, habitat mask, `landmark`,
#'   `tile_trim`, and target mode. Default `NULL` means you supply
#'   `target_qualities`, `source_qualities`, and `affinities` directly.
#' @param out_dir Folder for the tile outputs. One subfolder is created per
#'   output layer (for example, `"fcon"` and `"btwn"`). Keep it separate from
#'   `conscape_prep$asc_dir` and from folders that hold data or saved objects.
#' @param target_qualities,source_qualities,affinities Direct inputs, used
#'   only when `conscape_prep` is `NULL`. Supply either three single-layer
#'   `SpatRaster` objects on one grid (an untiled run) or three folders of
#'   matching `.asc` tiles. Target qualities mark cells that receive movement,
#'   source qualities mark cells that generate it, and affinities give the
#'   ease of moving between neighboring cells (higher is easier). Affinities
#'   are converted to the movement graph with
#'   `ConScape.graph_matrix_from_raster()`, so supply permeability, not
#'   resistance. The older names `hab_target`, `hab_src`, and `mov_prob` are
#'   still accepted.
#' @param clear_dir Logical. If `TRUE` (default), delete everything inside
#'   `out_dir` before writing, including files that ConScapeRtools did not
#'   create, so point `out_dir` only at a folder reserved for this run. If
#'   `FALSE` and `out_dir` is not empty, stop with an error.
#' @param landmark Positive integer giving the width, in cells, of the
#'   coarse-graining window. ConScape replaces each window of target cells
#'   with one landmark cell that carries their summed quality, which reduces
#'   the number of targets. Default `10L`. Ignored when `conscape_prep` is
#'   supplied, because the prep object records the value used to build the
#'   tiles. Use `1L` for no coarse graining, which sensitivity outputs
#'   require.
#' @param theta Positive number controlling how random the movement paths
#'   are. Values near 0 give nearly random walks; large values approach
#'   least-cost paths. Default `0.01`. [tile_design()] defaults to `0.1`, so
#'   pass the value you used there (`td$theta`) to keep the decay calibration
#'   valid.
#' @param distance_scale Positive number, in cost units, that sets how fast
#'   proximity decays with expected cost: proximity equals
#'   `exp(-cost / distance_scale)`. Larger values let distant cells contribute
#'   more. Default `150`. The right value depends on the cost surface and the
#'   species, so use the calibrated value from [tile_design()]. The older name
#'   `exp_d` is still accepted.
#' @param NA_val Has no effect. It is kept so older scripts that pass it still
#'   run. `NA` affinities are treated as cells outside the movement graph and
#'   `NA` qualities as zero quality.
#' @param mosaic Logical. If `TRUE` (default), reassemble tile outputs into
#'   continuous rasters with [mosaic_conscape()]. If `FALSE`, leave the tiles
#'   in `out_dir` and return their locations. Ignored for untiled runs.
#' @param jl_home Path to the `bin` folder that holds the Julia executable.
#'   Run `Sys.BINDIR` in Julia to print it.
#' @param parallel Logical. If `TRUE`, process tiles in parallel, in R or in
#'   Julia depending on `parallel_R` and `distributed`. Default `FALSE`
#'   processes tiles one at a time. Untiled runs must use `FALSE`.
#' @param workers Positive integer giving the number of parallel workers when
#'   `parallel = TRUE`. Default `1`.
#' @param blas_threads Positive integer giving the number of linear algebra
#'   (BLAS) threads each Julia worker may use. Default `1` avoids competing for
#'   cores when tiles already run in parallel.
#' @param distributed Logical. Used when `parallel = TRUE` and
#'   `parallel_R = FALSE`. `TRUE` runs tiles in separate Julia processes;
#'   `FALSE` (default) uses Julia threads in one process.
#' @param progress Logical. If `TRUE` (default), show a progress bar for
#'   serial tiled runs and pass the setting to Julia for threaded and
#'   distributed runs. R-parallel and untiled runs show no progress.
#' @param parallel_R Logical. If `TRUE`, run tiles in parallel R sessions with
#'   `future` and `future.apply`, each with its own Julia session. Default
#'   `FALSE` leaves parallel work to Julia.
#' @param backend Execution backend. `"classic"` (default) uses the Julia code
#'   bundled with ConScapeRtools. `"conscape_dev"` is disabled in this release
#'   because the audited upstream revision fails; it stops before starting
#'   Julia or touching files.
#' @param tile_trim Buffer width in map units. Taken from `conscape_prep` when
#'   that object is supplied. For an untiled run, each raster is padded with
#'   `NA` cells by `tile_trim` on every side before ConScape runs, and the
#'   outputs are cropped back to the original extent. The padding adds no
#'   habitat or movement. Default `0`.
#' @param cost_function How affinities are turned into movement costs
#'   (`ConScape.Grid(costs = ...)`). Named options are `"minuslog"` (default,
#'   cost equals `-log(affinity)`), `"inverse"`, `"odds_against"`,
#'   `"odds_for"`, and `"expminus"`. You can also supply a Julia function as a
#'   string, such as `"x -> -log(x)"`, which is applied with
#'   `ConScape.mapnz()`. Custom strings run as Julia code, so use only
#'   expressions you trust. The distance scale from [tile_design()] assumes
#'   `"minuslog"`.
#' @param connectivity_function How ConScape measures separation between
#'   cells. `"expected_cost"` (default) is the average cost of randomized
#'   shortest paths. The other options are `"least_cost_distance"`,
#'   `"free_energy_distance"`, `"survival_probability"`, and
#'   `"power_mean_proximity"`. The last two already return proximities, so
#'   `distance_scale` has no effect with them.
#' @param metrics Character vector of output maps to compute:
#'   `"connected_habitat"` (layer `fcon`), `"betweenness_kweighted"` (layer
#'   `btwn`), `"betweenness_qweighted"` (layer `btwn_qweighted`), and
#'   `"criticality"` (layer `criticality`). The aliases `"fcon"` and `"btwn"`
#'   are accepted. Default `c("betweenness_kweighted", "connected_habitat")`.
#'   Quality-weighted betweenness weights paths by source and target quality
#'   only, without proximity.
#' @param sensitivity Optional request for sensitivity or elasticity maps.
#'   Supply an object from [conscape_sensitivity()], `TRUE` for the default
#'   quality and linked affinity-cost elasticities, or a character vector of
#'   `wrt` values. Default `NULL` computes none.
#' @param centersize,buffer,window_shape,dev_mode,batch_grain,batch_ext Settings
#'   for the disabled `"conscape_dev"` backend. They are kept for a future
#'   upstream repair and have no effect in this release.
#' @param dev_project,install_dev_conscape,dev_conscape_rev,dev_conscape_url
#'   Julia project and installation settings for the disabled
#'   `"conscape_dev"` backend. They have no effect in this release.
#'   `dev_conscape_rev` defaults to the audited commit
#'   `"9aa05cc0b0c22b9d815d3051925010a2344eada0"`.
#' @param mosaic_chunk_size Positive integer giving the most tiles combined in
#'   one step during reassembly. Smaller values use less memory and more
#'   temporary files. Default `64L`. See `chunk_size` in [mosaic_conscape()].
#' @param stop_julia Logical. If `TRUE` (default), stop any running Julia
#'   session before the run starts, including one started outside
#'   ConScapeRtools, and close Julia when the run ends. Set `FALSE` to reuse
#'   an open session for repeated runs with the same settings, and call
#'   [conscape_julia_stop()] when finished. R-parallel runs start and stop
#'   Julia inside each worker and leave the main session alone.
#' @param hab_target,hab_src,mov_prob,exp_d Deprecated names for
#'   `target_qualities`, `source_qualities`, `affinities`, and
#'   `distance_scale`.
#'
#' @details
#' # Input forms
#'
#' Most analyses prepare tiles with [conscape_prep()] and pass the result to
#' `conscape_prep`. The prep object guarantees that the three inputs share one
#' tile layout and landmark grid, and it supplies the habitat mask and target
#' mode used during reassembly.
#'
#' Without a prep object, `run_conscape()` accepts either three `SpatRaster`
#' objects, which run untiled, or three folders of tiles. Folders must hold
#' the same non-empty set of `.asc` file names with matching single-layer
#' geometry. Folders carry no record of the target mode, so automatic
#' reassembly averages them (`method = "mosaic"`). Tiles built with
#' `target_mode = "center"` must be added instead: pass the prep object, or
#' set `mosaic = FALSE` and call [mosaic_conscape()] with `method = "sum"`.
#' Rasters reassembled from folders get no habitat mask, take their
#' coordinate reference system from the first tile file, and skip the checks
#' that stop criticality and sensitivity on center-mode tiles.
#'
#' Both [conscape_prep()] and `run_conscape()` can clear their folders, so
#' keep the tile folder, the run folder, and folders of durable files apart.
#'
#' # How tiles are combined
#'
#' Each output layer is reassembled with the method recorded in
#' `diagnostics$mosaic_method`:
#'
#' * Connected habitat and both betweenness layers are additive. Under
#'   `target_mode = "center"`, each tile holds the contribution of its own
#'   center targets, so tiles are summed. Under `target_mode = "full"`, each
#'   tile holds a complete local estimate, so the tile centers are kept.
#' * Criticality and sensitivity layers describe changes in a tile-wide
#'   summary rather than sums over targets, so they always use
#'   `method = "mosaic"`.
#'
#' When a prep object is supplied, reassembled rasters are `NA` wherever its
#' habitat mask is 0.
#'
#' # Parallel execution
#'
#' With `parallel = TRUE`, tiles run either in parallel R sessions
#' (`parallel_R = TRUE`), in Julia threads (`parallel_R = FALSE`,
#' `distributed = FALSE`), or in separate Julia processes
#' (`distributed = TRUE`). Each R worker starts Julia once for its batch of
#' tiles, and each distributed worker solves one tile at a time. `blas_threads`
#' applies in every mode.
#'
#' # Computation
#'
#' Connected habitat and both betweenness measures share one sparse matrix
#' factorization per tile. For expected cost, free energy distance, survival
#' probability, and power mean proximity, targets are processed in blocks of
#' at most 128 over the full tile graph. Summing by block can change the last
#' floating-point digits. With `"least_cost_distance"`, connected habitat
#' alone uses ConScape's `Grid` directly and quality-weighted betweenness
#' alone uses blocks; any other set of metrics builds full `GridRSP`
#' matrices. Criticality and sensitivity can also require full `GridRSP`
#' matrices, so allow more memory for those runs.
#'
#' # Checks before and after a run
#'
#' Most unsupported settings, mismatched tile sets, and geometry errors are
#' rejected before any output folder is cleared. Two sensitivity checks run
#' only after `out_dir` is cleared: R-parallel runs confirm that the
#' sensitivity build is installed inside each worker, and the requirement
#' that source and target qualities match is checked tile by tile.
#'
#' ConScape keeps only the largest connected part of the movement graph, so
#' a run stops if that would discard cells with positive quality and positive
#' affinity. Analyze disconnected parts separately rather than treating them
#' as unconnected habitat. Each tile is pruned on its own, so habitat that
#' connects to the rest of the landscape only through cells outside a tile's
#' buffer can stop a tiled run even when the untiled run succeeds. Widening
#' the buffer brings those connecting cells into the tile.
#'
#' A cell with zero affinity cannot be entered, so ConScape drops it from the
#' graph without stopping the run, together with any quality it holds. A tile
#' left with no reachable positive target, either because it has none or
#' because every positive target cell has zero affinity, is skipped rather
#' than solved. Julia writes empty outputs for it, read as `NA` in R, which
#' count as zero when tiles are summed and are ignored when tiles are
#' averaged. An untiled run in the same situation returns layers that are
#' entirely `NA`.
#'
#' With `landmark > 1`, windows cut by the tile edge and landmarks that fall
#' outside the movement graph can change the total reachable target quality.
#' Julia prints a warning to the console when this happens and the run stops
#' if all reachable target quality is lost. These console warnings are not R
#' warnings, so `warnings()` does not list them, and R-parallel workers do
#' not display them. Use `landmark = 1L` to avoid both effects.
#'
#' How a failed tile is handled depends on the execution mode. Serial and
#' R-parallel runs stop with an R error at the first failed tile and return
#' nothing. Julia-threaded and distributed runs record the failure in
#' `conscape_batch_diagnostics.csv` inside `out_dir` and continue with the
#' other tiles. Missing tile outputs or failed tiles then stop automatic
#' reassembly. With `mosaic = FALSE` they produce an R warning instead, so
#' check `diagnostics$output_validation` and `diagnostics$batch` before using
#' any output.
#'
#' # Criticality
#'
#' Criticality measures how much the total connected habitat in the graph
#' falls when one cell is effectively removed: ConScape sets the cell's source
#' and target qualities to 0 and its affinities to a value near 0. Values are
#' computed for target cells only; other cells are `NA`. Criticality is not a
#' sum over targets, so it cannot be split across tile centers. It requires
#' `connectivity_function = "expected_cost"` and stops with
#' `target_mode = "center"` preps. Run it untiled for landscape-level values,
#' or on `target_mode = "full"` tiles for tile-local estimates. On padded or
#' masked tiles, the totals include only cells retained in the graph.
#'
#' # Sensitivity
#'
#' Sensitivity layers are written to folders named after the output, such as
#' `"elasticity_quality"` or `"elasticity_affinity_cost_linked"`. They need
#' the ConScape build installed by [conscape_sensitivity_setup()]; without it,
#' the Julia step stops with a message. Tiled sensitivity requires a prep
#' built with `target_mode = "full"` and `landmark = 1L`, because ConScape's
#' analytical sensitivity requires target qualities equal to source qualities
#' in every tile. For the same reason, keep `target_threshold = 0` in
#' [conscape_prep()] for sensitivity preps, because the threshold is applied
#' to the target raster only. Analytical quality sensitivity and
#' eigenanalysis need a full node-by-node matrix, so allow memory for it. If
#' some retained cells have zero quality, Julia prints a warning and keeps
#' them as zero-weight targets.
#'
#' Tiled sensitivity remains a tile-local approximation: each tile
#' differentiates its own tile-wide summary, not the landscape-wide one. Check
#' how the estimates change as the buffer grows, and run sensitivity untiled
#' whenever the landscape fits in one graph. See [conscape_sensitivity()] and
#' `vignette("v04-sensitivity", package = "ConScapeRtools")`.
#'
#' @return
#' The form of the result depends on the inputs.
#'
#' * **Tiles with `mosaic = TRUE`:** an object of class `"ConScapeResults"`,
#'   a named list with one `SpatRaster` per output layer (`fcon`, `btwn`,
#'   `btwn_qweighted`, `criticality`, or a sensitivity layer such as
#'   `elasticity_quality`), plus:
#'   * `outdirs`: named list of the tile folder for each layer, for example
#'     `outdirs$fcon`;
#'   * `diagnostics`: a list recording the `backend`, `parallel`,
#'     `parallel_R`, `distributed`, `workers`, and `blas_threads` settings as
#'     requested (so `distributed = TRUE` is recorded even when
#'     `parallel = FALSE`); `output_validation`, a check that every expected
#'     tile output exists; `batch`, the Julia batch report when one was
#'     written; and `mosaic_method`, the reassembly method for each layer.
#' * **Tiles with `mosaic = FALSE`:** a `"ConScapeResults"` object with
#'   `outdirs` and `diagnostics` only. `diagnostics$mosaic_method` tells you
#'   which `method` to pass to [mosaic_conscape()] for each layer.
#' * **Untiled `SpatRaster` inputs:** a multi-layer `SpatRaster` with one
#'   layer per output, named `fcon`, `btwn`, and so on. Read
#'   `attr(result, "ConScapeRtools_diagnostics")` for the run settings and
#'   output checks. The raster is stored in a temporary GeoTIFF that lasts
#'   for the current R session, separate from `out_dir`, so a later run that
#'   clears `out_dir` does not affect it. Save it with [terra::writeRaster()]
#'   to keep it.
#'
#' **How to read the output.** `fcon` is in units of source quality times
#' target quality, so compare values within a run rather than across runs
#' with different inputs. Summing `fcon` over the landscape gives a single
#' index of connected habitat. `btwn` is a relative flow index: compare cells
#' within a map, and look for narrow bands of high values that link habitat
#' patches. Print the result for the layer names, call `summary()` for each
#' layer's range, and use `plot()` to map them.
#'
#' @seealso [conscape_prep()] for the previous step, [tile_design()] for
#'   `theta` and `distance_scale`, [mosaic_conscape()] for manual reassembly,
#'   [conscape_sensitivity()], [conscape_api_slots()], and
#'   [plot.ConScapeResults()]. The workflow is introduced in
#'   `vignette("v01-getting-started", package = "ConScapeRtools")`.
#' @export
#' @examples
#' \dontrun{
#' library(ConScapeRtools)
#'
#' ## Import example data
#' s <- system.file("extdata", "suitability.asc", package = "ConScapeRtools")
#' habitat <- terra::rast(s)
#'
#' a <- system.file("extdata", "affinity.asc", package = "ConScapeRtools")
#' affinity <- terra::rast(a)
#'
#' jl_home <- "/path/to/julia/bin" # Sys.BINDIR in Julia
#' analysis_dir <- file.path(tempdir(), "conscape_analysis")
#' tile_dir <- file.path(analysis_dir, "tiles")
#' object_dir <- file.path(analysis_dir, "saved_objects")
#' dir.create(object_dir, recursive = TRUE, showWarnings = FALSE)
#' ## Never save durable objects inside tile_dir or a run output directory.
#'
#' ## Calibrate decay and tiling parameters
#' td <- tile_design(r_mov    = affinity,
#'                   r_target = habitat,
#'                   max_d    = 8500,
#'                   theta    = 0.15,
#'                   jl_home  = jl_home,
#'                   landmark = 5L)
#'
#' ## Prepare tiled rasters
#' prep <- conscape_prep(tile_d         = td$tile_d,
#'                       tile_trim      = td$tile_trim,
#'                       asc_dir        = tile_dir,
#'                       r_target       = habitat,
#'                       r_mov          = affinity,
#'                       r_src          = habitat,
#'                       clear_dir      = TRUE,
#'                       landmark       = td$landmark)
#'
#' ## Serial run (tiled)
#' cs_serial <- run_conscape(out_dir        = file.path(analysis_dir, "serial_run"),
#'                           conscape_prep  = prep,
#'                           theta          = td$theta,
#'                           distance_scale = td$distance_scale,
#'                           jl_home        = jl_home)
#' cs_serial
#' summary(cs_serial)
#'
#' ## R-parallel run
#' cs_r <- run_conscape(out_dir        = file.path(analysis_dir, "r_parallel_run"),
#'                      conscape_prep  = prep,
#'                      theta          = td$theta,
#'                      distance_scale = td$distance_scale,
#'                      jl_home        = jl_home,
#'                      parallel       = TRUE,
#'                      workers        = 4,
#'                      parallel_R     = TRUE)
#'
#' ## Julia threaded parallel
#' cs_thread <- run_conscape(out_dir        = file.path(analysis_dir, "threaded_run"),
#'                           conscape_prep  = prep,
#'                           theta          = td$theta,
#'                           distance_scale = td$distance_scale,
#'                           jl_home        = jl_home,
#'                           parallel       = TRUE,
#'                           workers        = 4)
#'
#' ## Julia distributed parallel
#' cs_dist <- run_conscape(out_dir        = file.path(analysis_dir, "distributed_run"),
#'                         conscape_prep  = prep,
#'                         theta          = td$theta,
#'                         distance_scale = td$distance_scale,
#'                         jl_home        = jl_home,
#'                         parallel       = TRUE,
#'                         workers        = 4,
#'                         distributed    = TRUE)
#' plot(cs_dist)
#'
#' ## Untiled run, only suitable for small to moderate rasters
#' cs_single <- run_conscape(out_dir          = file.path(analysis_dir, "untiled_run"),
#'                           target_qualities = habitat,
#'                           source_qualities = habitat,
#'                           affinities       = affinity,
#'                           theta            = td$theta,
#'                           distance_scale   = td$distance_scale,
#'                           landmark         = 5L,
#'                           jl_home          = jl_home)
#'
#' terra::plot(cs_serial$fcon - cs_single$fcon, main = "Tiled minus untiled")
#' terra::layerCor(c(cs_single$fcon, cs_serial$fcon), fun = "cor")
#' terra::layerCor(c(cs_single$btwn, cs_serial$btwn), fun = "cor")
#'
#' ## The experimental dev backend is disabled. Its retained API and repair
#' ## criteria are described in vignette("v03-validation-performance").
#' }
#' @author Bill Peterman
#' @importFrom JuliaConnectoR juliaImport juliaEval juliaSetupOk juliaGet juliaCall stopJulia
run_conscape <- function(conscape_prep = NULL,
                         out_dir,
                         target_qualities = NULL,
                         source_qualities = NULL,
                         affinities = NULL,
                         clear_dir = TRUE,
                         landmark = 10L,
                         theta = 0.01,
                         distance_scale = 150,
                         NA_val = 1e-50,
                         mosaic = TRUE,
                         jl_home,
                         parallel = FALSE,
                         workers = 1,
                         distributed = FALSE,
                         progress = TRUE,
                         parallel_R = FALSE,
                         backend = c("classic", "conscape_dev"),
                         tile_trim = 0,
                         cost_function = "minuslog",
                         connectivity_function = "expected_cost",
                         metrics = c("betweenness_kweighted", "connected_habitat"),
                         sensitivity = NULL,
                         centersize = NULL,
                         buffer = NULL,
                         window_shape = c("square", "circle"),
                         dev_mode = c("windowed", "batch"),
                         batch_grain = NULL,
                         batch_ext = ".tif",
                         dev_project = NULL,
                         install_dev_conscape = FALSE,
                         dev_conscape_rev = "9aa05cc0b0c22b9d815d3051925010a2344eada0",
                         dev_conscape_url = "https://github.com/ConScape/ConScape.jl",
                         blas_threads = 1L,
                         mosaic_chunk_size = 64L,
                         stop_julia = TRUE,
                         hab_target = NULL,
                         hab_src = NULL,
                         mov_prob = NULL,
                         exp_d = NULL){
  old_julia_env <- Sys.getenv(
    c("JULIA_BINDIR", "JULIA_NUM_THREADS", "JULIA_PROJECT"),
    unset = NA_character_
  )
  on.exit({
    for (name in names(old_julia_env)) {
      restore_conscape_envvar(name, unname(old_julia_env[[name]]))
    }
  }, add = TRUE)

  ## --- resolve deprecated aliases ---
  if (!is.null(hab_target)) {
    if (!is.null(target_qualities)) {
      stop("Use either target_qualities or hab_target, not both.", call. = FALSE)
    }
    target_qualities <- hab_target
  }
  if (!is.null(hab_src)) {
    if (!is.null(source_qualities)) {
      stop("Use either source_qualities or hab_src, not both.", call. = FALSE)
    }
    source_qualities <- hab_src
  }
  if (!is.null(mov_prob)) {
    if (!is.null(affinities)) {
      stop("Use either affinities or mov_prob, not both.", call. = FALSE)
    }
    affinities <- mov_prob
  }
  if (!is.null(exp_d)) {
    if (!missing(distance_scale)) {
      stop("Use either distance_scale or exp_d, not both.", call. = FALSE)
    }
    distance_scale <- exp_d   # legacy: override the default 150
  }
  ## Map internal names used throughout body
  hab_target <- target_qualities
  hab_src    <- source_qualities
  mov_prob   <- affinities
  exp_d      <- distance_scale
  if (!is.numeric(exp_d) || length(exp_d) != 1L || is.na(exp_d) || !is.finite(exp_d) || exp_d <= 0) {
    stop("distance_scale/exp_d must be a single positive numeric value.", call. = FALSE)
  }
  if (!is.numeric(theta) || length(theta) != 1L || is.na(theta) || !is.finite(theta) || theta <= 0) {
    stop("theta must be a single positive numeric value.", call. = FALSE)
  }
  if (!is.numeric(landmark) || length(landmark) != 1L || is.na(landmark) ||
      !is.finite(landmark) || landmark < 1 || landmark > .Machine$integer.max || landmark != floor(landmark)) {
    stop("landmark must be a positive integer.", call. = FALSE)
  }
  if (!is.numeric(workers) || length(workers) != 1L || is.na(workers) ||
      !is.finite(workers) || workers < 1 || workers > .Machine$integer.max || workers != floor(workers)) {
    stop("workers must be a positive integer.", call. = FALSE)
  }
  if (!is.logical(stop_julia) || length(stop_julia) != 1L || is.na(stop_julia)) {
    stop("stop_julia must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(blas_threads) || length(blas_threads) != 1L ||
      is.na(blas_threads) || !is.finite(blas_threads) || blas_threads < 1 ||
      blas_threads > .Machine$integer.max ||
      blas_threads != floor(blas_threads)) {
    stop("blas_threads must be a positive integer.", call. = FALSE)
  }
  logical_args <- list(
    clear_dir = clear_dir,
    mosaic = mosaic,
    parallel = parallel,
    distributed = distributed,
    progress = progress,
    parallel_R = parallel_R,
    install_dev_conscape = install_dev_conscape,
    stop_julia = stop_julia
  )
  invalid_logical <- vapply(
    logical_args,
    function(x) !is.logical(x) || length(x) != 1L || is.na(x),
    logical(1)
  )
  if (any(invalid_logical)) {
    stop(
      names(logical_args)[which(invalid_logical)[1L]],
      " must be TRUE or FALSE.",
      call. = FALSE
    )
  }
  if (!is.numeric(mosaic_chunk_size) || length(mosaic_chunk_size) != 1L ||
      is.na(mosaic_chunk_size) || !is.finite(mosaic_chunk_size) ||
      mosaic_chunk_size > .Machine$integer.max ||
      mosaic_chunk_size < 1 || mosaic_chunk_size != floor(mosaic_chunk_size)) {
    stop("mosaic_chunk_size must be a positive integer.", call. = FALSE)
  }

  landmark <- as.integer(landmark)
  workers <- as.integer(workers)
  blas_threads <- as.integer(blas_threads)
  mosaic_chunk_size <- as.integer(mosaic_chunk_size)
  backend <- match.arg(backend)
  window_shape <- match.arg(window_shape)
  dev_mode <- match.arg(dev_mode)
  if (!is.null(batch_grain) &&
      (!is.numeric(batch_grain) || length(batch_grain) != 1L ||
       is.na(batch_grain) || !is.finite(batch_grain) || batch_grain < 1 ||
       batch_grain > .Machine$integer.max ||
       batch_grain != floor(batch_grain))) {
    stop("batch_grain must be NULL or a positive integer.", call. = FALSE)
  }
  if (!is.null(batch_grain)) batch_grain <- as.integer(batch_grain)
  if (!is.character(batch_ext) || length(batch_ext) != 1L ||
      !nzchar(batch_ext)) {
    stop("batch_ext must be a non-empty character string.", call. = FALSE)
  }
  if (!is.null(dev_project) &&
      (!is.character(dev_project) || length(dev_project) != 1L ||
       is.na(dev_project) || !nzchar(dev_project))) {
    stop("dev_project must be NULL or a single non-empty character string.", call. = FALSE)
  }
  if (!is.logical(install_dev_conscape) || length(install_dev_conscape) != 1L ||
      is.na(install_dev_conscape)) {
    stop("install_dev_conscape must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.character(dev_conscape_rev) || length(dev_conscape_rev) != 1L ||
      is.na(dev_conscape_rev) || !nzchar(dev_conscape_rev)) {
    stop("dev_conscape_rev must be a single non-empty character string.", call. = FALSE)
  }
  if (!is.character(dev_conscape_url) || length(dev_conscape_url) != 1L ||
      is.na(dev_conscape_url) || !nzchar(dev_conscape_url)) {
    stop("dev_conscape_url must be a single non-empty character string.", call. = FALSE)
  }
  cost_function <- normalize_conscape_cost_function(cost_function)
  connectivity_function <- normalize_conscape_connectivity_function(connectivity_function)
  metrics <- normalize_conscape_metrics(metrics)
  sensitivity <- normalize_conscape_sensitivity(sensitivity)
  validate_sensitivity_model(sensitivity, connectivity_function, cost_function, theta)
  output_specs <- conscape_output_specs(metrics, sensitivity)
  sensitivity_wrt <- if (is.null(sensitivity)) "" else sensitivity$wrt
  sensitivity_method <- if (is.null(sensitivity)) "analytical" else sensitivity$method
  sensitivity_landscape_measure <- if (is.null(sensitivity)) "sum" else sensitivity$landscape_measure
  sensitivity_unitless <- if (is.null(sensitivity)) TRUE else sensitivity$unitless
  sensitivity_one_out_of <- if (is.null(sensitivity)) 1L else sensitivity$one_out_of
  sensitivity_diagvalue <- if (is.null(sensitivity)) NULL else sensitivity$diagvalue
  sensitivity_target_equal_source <- if (is.null(sensitivity)) TRUE else sensitivity$target_equal_source
  sensitivity_require_landmark_one <- if (is.null(sensitivity)) TRUE else sensitivity$require_landmark_one

  # Sensitivity precondition: target_equal_source = TRUE.
  #
  # ConScape's analytical sensitivity (and its simulation counterpart) is only
  # well-defined when each tile's per-cell target qualities equal its per-cell
  # source qualities. The corrected `target_mode = "center"` semantics
  # deliberately sets target = (center cells only) while source = (full
  # buffered window), which violates that precondition inside every tile and
  # also makes the sum-mosaic reduction inappropriate for per-cell
  # sensitivity surfaces (they are tile-local landscape-summary derivatives,
  # not pairwise contributions that partition disjointly over tiles).
  #
  # Until a center-mode-compatible sensitivity reduction is proven, refuse
  # the combination and tell the user to recreate the prep with
  # target_mode = "full". This must fire before we start Julia / clear
  # out_dir so the failure is recoverable.
  if (!is.null(sensitivity) &&
      !is.null(conscape_prep) &&
      inherits(conscape_prep, "ConScapeRtools_prep") &&
      identical(conscape_prep$target_mode, "center")) {
    stop(
      "ConScape sensitivity is not valid under target_mode = \"center\".\n",
      "Center-mode tiles use target = center cells and source = full buffered\n",
      "window, which violates ConScape.sensitivity's `target_equal_source = TRUE`\n",
      "precondition inside every tile, and the sum-mosaic reduction is not\n",
      "appropriate for per-cell sensitivity surfaces.\n",
      "\n",
      "Workaround: recreate the prep with target_mode = \"full\":\n",
      "  prep_sens <- conscape_prep(..., target_mode = \"full\", landmark = 1L)\n",
      "\n",
      "Note that tiled sensitivity (even under full mode) is a tile-local\n",
      "approximation to landscape-level sensitivity; for strict correctness,\n",
      "run sensitivity untiled when the landscape fits in a single graph.",
      call. = FALSE
    )
  }

  # Complete preflight before starting Julia or clearing any working directory.
  inputs <- list(hab_target, hab_src, mov_prob)
  protected <- conscape_input_sources(inputs)
  if (!is.null(conscape_prep)) {
    if (!inherits(conscape_prep, "ConScapeRtools_prep")) {
      stop("conscape_prep must be a ConScapeRtools_prep object.", call. = FALSE)
    }
    if (any(!vapply(inputs, is.null, logical(1)))) {
      stop("Use either conscape_prep or direct inputs, not both.", call. = FALSE)
    }
    protected <- c(protected, conscape_prep$asc_dir, conscape_prep$target,
                   conscape_prep$src, conscape_prep$mov)
  } else if (all(vapply(inputs, is.character, logical(1)))) {
    protected <- c(protected, unlist(inputs, use.names = FALSE))
  }
  validate_conscape_output_dir(out_dir, clear_dir, protected)
  out_dir <- path.expand(out_dir)
  single_rast <- is.null(conscape_prep) && any(vapply(inputs, inherits, logical(1), "SpatRaster"))
  target_mask <- NULL
  if (single_rast) {
    validate_conscape_rasters(inputs)
    if (parallel && identical(backend, "classic")) {
      stop("Parallel tile execution requires tiled inputs; use parallel = FALSE for a single raster.", call. = FALSE)
    }
  } else if (!is.null(conscape_prep)) {
    target_dir <- conscape_prep$target
    src_dir <- conscape_prep$src
    mov_dir <- conscape_prep$mov
    landmark <- conscape_prep$landmark
    tile_trim <- conscape_prep$tile_trim
    target_mask <- terra::rast(file.path(conscape_prep$asc_dir, "mask", "mask.asc"))
  } else if (identical(backend, "classic")) {
    target_dir <- hab_target
    src_dir <- hab_src
    mov_dir <- mov_prob
  }
  if (!single_rast && identical(backend, "classic")) {
    hab_target <- conscape_tile_manifest(target_dir, src_dir, mov_dir)
    recorded <- conscape_prep$tile_diagnostics
    if (all(c("file", "written") %in% names(recorded)) &&
        !setequal(hab_target, recorded$file[recorded$written])) {
      stop("Tile files do not match the written tiles recorded by conscape_prep().",
           call. = FALSE)
    }
    hab_src <- mov_prob <- hab_target
  }
  validate_nonnegative_scalar(tile_trim, "tile_trim")
  if (!is.numeric(landmark) || length(landmark) != 1L || is.na(landmark) ||
      !is.finite(landmark) || landmark < 1 || landmark > .Machine$integer.max ||
      landmark != floor(landmark)) {
    stop("landmark must be a positive integer.", call. = FALSE)
  }
  landmark <- as.integer(landmark)
  if (!is.null(sensitivity) && isTRUE(sensitivity_require_landmark_one) && landmark != 1L) {
    stop("ConScape sensitivity requires landmark = 1L. When using conscape_prep, create that object with landmark = 1L.", call. = FALSE)
  }
  if ("criticality" %in% metrics) {
    if (!identical(connectivity_function, "expected_cost")) {
      stop("criticality only supports connectivity_function = \"expected_cost\".", call. = FALSE)
    }
    if (!is.null(conscape_prep) && identical(conscape_prep$target_mode, "center")) {
      stop("criticality is not additive under target_mode = \"center\". Use an untiled run or target_mode = \"full\" for tile-local estimates.", call. = FALSE)
    }
  }

  if (identical(backend, "conscape_dev")) {
    return(run_conscape_dev_backend(
      conscape_prep = conscape_prep,
      out_dir = out_dir,
      target_qualities = hab_target,
      source_qualities = hab_src,
      affinities = mov_prob,
      clear_dir = clear_dir,
      landmark = landmark,
      theta = theta,
      distance_scale = exp_d,
      jl_home = jl_home,
      parallel = parallel,
      workers = workers,
      progress = progress,
      metrics = metrics,
      connectivity_function = connectivity_function,
      cost_function = cost_function,
      sensitivity = sensitivity,
      centersize = centersize,
      buffer = buffer,
      window_shape = window_shape,
      dev_mode = dev_mode,
      batch_grain = batch_grain,
      batch_ext = batch_ext,
      dev_project = dev_project,
      install_dev_conscape = install_dev_conscape,
      dev_conscape_rev = dev_conscape_rev,
      dev_conscape_url = dev_conscape_url,
      blas_threads = blas_threads,
      stop_julia = stop_julia
    ))
  }

  use_parent_julia <- !(parallel && parallel_R)
  if (isTRUE(stop_julia) && use_parent_julia) {
    stop_conscape_julia()
    on.exit({
      cs_out <- NULL
      stop_conscape_julia()
    }, add = TRUE)
  } else if (isTRUE(parallel) && isFALSE(parallel_R) && isFALSE(distributed) && conscape_julia_status()) {
    current_threads <- try(suppressMessages(juliaEval("Threads.nthreads()")), silent = TRUE)
    if (inherits(current_threads, "try-error") ||
        !identical(as.integer(current_threads), as.integer(workers))) {
      warning(
        "Reusing an existing Julia session may not honor the requested workers value. ",
        "Julia thread count is fixed when Julia starts. Call conscape_julia_stop() ",
        "or set stop_julia = TRUE before changing threaded Julia settings.",
        call. = FALSE
      )
    }
  }

  if(parallel & isFALSE(parallel_R) & isFALSE(distributed)){
    Sys.setenv(JULIA_NUM_THREADS = workers)
  }

  if (use_parent_julia) {
    conscape_julia_start(jl_home, quiet = TRUE)
    if (!is.null(sensitivity)) {
      fun <- if (sensitivity_method == "simulation") "sensitivity_simulation" else "sensitivity"
      if (!isTRUE(juliaEval(paste0("isdefined(ConScape, :", fun, ")")))) {
        stop("ConScape.", fun, " is unavailable. Run conscape_sensitivity_setup(jl_home) ",
             "and restart Julia before requesting sensitivity.", call. = FALSE)
      }
    }
  }

  if (dir.exists(out_dir) && clear_dir &&
      unlink(out_dir, recursive = TRUE, force = TRUE, expand = FALSE) != 0L) {
    stop("Could not clear out_dir. Check permissions or open files.", call. = FALSE)
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(out_dir)) stop("Could not create out_dir.", call. = FALSE)

  if (single_rast) {
    # Isolated files prevent a failed write from reusing stale inputs.
    input_dir <- tempfile("conscape-inputs-")
    dir.create(input_dir)
    on.exit(unlink(input_dir, recursive = TRUE), add = TRUE)
    input_names <- c("hab_target.asc", "hab_src.asc", "mov_prob.asc")
    for (i in seq_along(inputs)) {
      r_use <- inputs[[i]]
      if (tile_trim > 0) r_use <- terra::extend(r_use, terra::ext(r_use) + tile_trim)
      terra::writeRaster(r_use, file.path(input_dir, input_names[i]),
                         overwrite = TRUE, NAflag = -9999)
    }
    hab_target_dir <- hab_src_dir <- mov_prob_dir <- input_dir
  }

  # Honor BLAS limits in serial and threaded runs, and restore a reused session.
  if (use_parent_julia) {
    old_blas <- juliaEval("using LinearAlgebra; BLAS.get_num_threads()")
    on.exit(try(juliaEval(paste0("BLAS.set_num_threads(", as.integer(old_blas), "); nothing")),
                silent = TRUE), add = TRUE, after = FALSE)
    invisible(juliaEval(paste0("BLAS.set_num_threads(", blas_threads, "); nothing")))
  }

  # Parallel ----------------------------------------------------------------
  if(isTRUE(parallel)) {

    # **In R ------------------------------------------------------------------

    if(parallel_R){
      old_future_plan <- future::plan()
      on.exit(future::plan(old_future_plan), add = TRUE)
      future::plan(future::multisession, workers = workers)

      # Initialize Julia once per R worker, then process its bounded tile batch.
      groups <- split(seq_along(hab_target),
                      rep_len(seq_len(min(workers, length(hab_target))), length(hab_target)))
      conscape_file <- conscape_include("conscape.jl")
      cs_out <- future_lapply(groups, function(indices) {
          on.exit(stop_conscape_julia(), add = TRUE)
          Sys.setenv(JULIA_NUM_THREADS = "1")
          Sys.setenv(JULIA_BINDIR = jl_home)
          invisible(juliaEval(conscape_file))
          invisible(juliaEval(paste0("using LinearAlgebra; BLAS.set_num_threads(", blas_threads, ")")))

          lapply(indices, function(i) cs_par.func(i,
                      .jl_home = jl_home,
                      .hab_target = hab_target,
                      .hab_src = hab_src,
                      .mov_prob = mov_prob,
                      .src_dir = src_dir,
                      .mov_dir = mov_dir,
                      .target_dir = target_dir,
                      .out_dir = out_dir,
                      .landmark = landmark,
                      .theta = theta,
                      .exp_d = exp_d,
                      .NA_val = NA_val,
                      .metrics = metrics,
                      .connectivity_function = connectivity_function,
                      .cost_function = cost_function,
                      .sensitivity_wrt = sensitivity_wrt,
                      .sensitivity_method = sensitivity_method,
                      .sensitivity_landscape_measure = sensitivity_landscape_measure,
                      .sensitivity_unitless = sensitivity_unitless,
                      .sensitivity_one_out_of = sensitivity_one_out_of,
                      .sensitivity_diagvalue = sensitivity_diagvalue,
                      .sensitivity_target_equal_source = sensitivity_target_equal_source,
                      .sensitivity_require_landmark_one = sensitivity_require_landmark_one))
        })
      cs_out <- do.call(c, cs_out)

    } else{
      if(!juliaSetupOk() && isFALSE(distributed)){
        Sys.setenv(JULIA_NUM_THREADS = workers)
        Sys.setenv(JULIA_BINDIR = jl_home)
        # juliaCall("addprocs", workers)
      }
      if(!juliaSetupOk())
        stop("Check that the path to the Julia binary directory is correct")


      # Threaded ----------------------------------------------------------------
      if(isFALSE(distributed)){
        juliaEval('println("Available threads: ", Threads.nthreads())')
        conscape_file <- conscape_include("conscape.jl")
        conscape_batch_file <- conscape_include("conscape_batch.jl")
        invisible(juliaEval(conscape_file))
        invisible(juliaEval(conscape_batch_file))

        max_retries <- 1L
        invisible(cs_out <- juliaCall_conscape("conscape_batch",
                                                src_dir, mov_dir, target_dir, out_dir,
                                                hab_target, hab_src, mov_prob,
                                                landmark, theta, exp_d, NA_val,
                                                max_retries, progress, blas_threads,
                                                metrics, connectivity_function, cost_function,
                                                sensitivity_wrt, sensitivity_method,
                                                sensitivity_landscape_measure, sensitivity_unitless,
                                                sensitivity_one_out_of, sensitivity_diagvalue,
                                                sensitivity_target_equal_source,
                                                sensitivity_require_landmark_one))

      } else {

        # Distributed -------------------------------------------------------------
        invisible(juliaEval("using Distributed"))
        created_workers <- juliaEval(paste0("addprocs(", workers, "; exeflags=\"--threads=1\")"))
        on.exit(try(juliaCall("rmprocs", created_workers), silent = TRUE), add = TRUE, after = FALSE)

        # Load only on this call's workers. Existing caller workers are not ours.
        conscape_file <- conscape_include("conscape.jl", created_workers)
        conscape_batch_file <- conscape_include("conscape_batch_distributed.jl", created_workers)
        invisible(juliaEval(conscape_file))
        invisible(juliaEval(conscape_batch_file))

        max_retries <- 1L
        invisible(cs_out <- juliaCall_conscape("conscape_batch_distributed",
                                                src_dir, mov_dir, target_dir, out_dir,
                                                hab_target, hab_src, mov_prob,
                                                landmark, theta, exp_d, NA_val,
                                                max_retries, progress, blas_threads,
                                                metrics, connectivity_function, cost_function,
                                                sensitivity_wrt, sensitivity_method,
                                                sensitivity_landscape_measure, sensitivity_unitless,
                                                sensitivity_one_out_of, sensitivity_diagvalue,
                                                sensitivity_target_equal_source,
                                                sensitivity_require_landmark_one, created_workers))
      }
    }


  } else {  ## End parallel
    # Serial ----------------------------------------------------------------

    if(!juliaSetupOk())
      Sys.setenv(JULIA_BINDIR = jl_home)
    if(!juliaSetupOk())
      stop("Check that the path to the Julia binary directory is correct")

    # Load dependencies
    juliaEval('using ConScape, SparseArrays, Statistics')

    # Include files with proper path handling
    invisible(juliaEval(conscape_include("conscape.jl")))

    if(single_rast){
      ## Julia order
      iter <- ""

      suppressMessages({cs_out <- juliaCall_conscape('conscape',
                                                     normalizePath(hab_src_dir, winslash = "/"),
                                                     normalizePath(mov_prob_dir, winslash = "/"),
                                                     normalizePath(hab_target_dir, winslash = "/"),
                                                     out_dir,
                                                     "hab_target.asc", "hab_src.asc", "mov_prob.asc",
                                                     # hab_target_file, hab_src_file, mov_prob_file,
                                                     landmark, theta, exp_d, NA_val, iter,
                                                     metrics, connectivity_function, cost_function,
                                                     sensitivity_wrt, sensitivity_method,
                                                     sensitivity_landscape_measure, sensitivity_unitless,
                                                     sensitivity_one_out_of, sensitivity_diagvalue,
                                                     sensitivity_target_equal_source,
                                                     sensitivity_require_landmark_one)})
    } else {


      iters <- max(length(hab_target),1)

      if(isTRUE(progress)){
        pb <- txtProgressBar(min = 0, max = iters,
                             initial = 0, char = "+", style = 3)
        on.exit(close(pb), add = TRUE)
      }

      for(i in 1:iters){

        iter <- paste0('-iter_', i)
        r_target <- hab_target[i]
        r_source <- hab_src[i]
        r_res <- mov_prob[i]

        suppressMessages({cs_out <- juliaCall_conscape('conscape',
                                                       src_dir, mov_dir, target_dir, out_dir,
                                                       r_target, r_source, r_res,
                                                       landmark, theta, exp_d, NA_val, iter,
                                                       metrics, connectivity_function, cost_function,
                                                       sensitivity_wrt, sensitivity_method,
                                                       sensitivity_landscape_measure, sensitivity_unitless,
                                                       sensitivity_one_out_of, sensitivity_diagvalue,
                                                       sensitivity_target_equal_source,
                                                       sensitivity_require_landmark_one)})

        if(isTRUE(progress)){
          setTxtProgressBar(pb,i)
        }
      } ## End for loop
    } ## End single ifelse
  } ## End parallel ifelse

  expected_outputs <- if (isTRUE(single_rast)) 1L else length(hab_target)
  output_validation <- validate_conscape_outputs(
    out_dir = out_dir,
    output_specs = output_specs,
    expected_tiles = expected_outputs
  )
  batch_diagnostics <- read_conscape_batch_diagnostics(out_dir)
  # A failed writer can leave a file with the expected name. A complete
  # file count alone cannot override a failed solve in Julia's job log.
  if (any(batch_diagnostics$status == "failed", na.rm = TRUE)) {
    if (isTRUE(mosaic)) {
      stop("Julia reported failed tiles. Refusing to mosaic. Inspect conscape_batch_diagnostics.csv.",
           call. = FALSE)
    }
    warning("Julia reported failed tiles. Inspect conscape_batch_diagnostics.csv.", call. = FALSE)
  }
  if (any(!output_validation$ok)) {
    missing_layers <- paste(output_validation$layer[!output_validation$ok], collapse = ", ")
    if (isTRUE(mosaic) && !single_rast) {
      stop("Incomplete ConScape outputs for ", missing_layers,
           "; refusing to mosaic missing contributions. Inspect the output directory and batch diagnostics.", call. = FALSE)
    }
    if (isTRUE(parallel)) {
      warning(
        "\n\nParallel execution failed for some or all requested output tiles: ",
        missing_layers,
        "\nInspect results carefully.\n",
        call. = FALSE
      )
    } else {
      warning(
        "ConScape execution did not create all requested output tiles: ",
        missing_layers,
        call. = FALSE
      )
    }
  }

  run_diagnostics <- list(
    backend = backend,
    parallel = isTRUE(parallel),
    parallel_R = isTRUE(parallel_R),
    distributed = isTRUE(distributed),
    workers = as.integer(workers),
    blas_threads = blas_threads,
    output_validation = output_validation,
    batch = batch_diagnostics
  )

  output_dirs <- lapply(output_specs, function(spec) {
    normalizePath(file.path(out_dir, spec$dir), mustWork = FALSE)
  })
  names(output_dirs) <- vapply(output_specs, `[[`, character(1), "layer")

  target_mode_for_mosaic <- if (!is.null(conscape_prep) &&
                                inherits(conscape_prep, "ConScapeRtools_prep")) {
    conscape_prep$target_mode
  } else {
    NULL
  }
  run_diagnostics$mosaic_method <- vapply(output_specs, function(spec) {
    pick_mosaic_method(spec, target_mode_for_mosaic)
  }, character(1))
  names(run_diagnostics$mosaic_method) <- vapply(
    output_specs,
    `[[`,
    character(1),
    "layer"
  )

  make_result_shell <- function() {
    shell <- list(outdirs = output_dirs, diagnostics = run_diagnostics)
    class(shell) <- "ConScapeResults"
    shell
  }

  read_surface_dir <- function(spec) {
    files <- list.files(
      normalizePath(file.path(out_dir, spec$dir), mustWork = FALSE),
      pattern = "\\.asc$|\\.tif$",
      full.names = TRUE
    )
    if (length(files) == 0L) {
      stop("No raster output found for ", spec$layer, call. = FALSE)
    }
    terra::rast(files)
  }

  if(isTRUE(mosaic) & isFALSE(single_rast)){
    # Mosaic reduction is now picked per output spec via pick_mosaic_method().
    # Background:
    #   - "additive" outputs (fcon, btwn, btwn_qweighted): per-tile
    #     values are partial sums over the disjoint per-tile center targets.
    #     Under center mode they sum across tiles to reconstruct untiled
    #     ("sum"); under legacy full mode they are tile-local estimates
    #     that get smoothed by mean mosaic ("mosaic").
    #   - "averageable" outputs (criticality, sensitivity / elasticity_*): values
    #     are tile-local landscape-summary derivatives, NOT pairwise sums.
    #     They are always mean-mosaicked ("mosaic") regardless of target_mode.
    # Apply the prepared mask once per surface, preserving the standalone
    # mosaic_conscape() convention for callers supplying their own zero mask.
    if (!is.null(target_mask)) target_mask[target_mask == 0] <- NA
    rasters <- lapply(output_specs, function(spec) {
      spec_method <- pick_mosaic_method(spec, target_mode_for_mosaic)
      mosaic_conscape(out_dir = file.path(out_dir, spec$dir),
                      tile_trim = tile_trim,
                      method = spec_method,
                      mask = target_mask,
                      crs = if (is.null(target_mask)) NULL else terra::crs(target_mask),
                      chunk_size = mosaic_chunk_size)
    })
    names(rasters) <- vapply(output_specs, `[[`, character(1), "layer")

    out <- c(rasters, list(outdirs = output_dirs, diagnostics = run_diagnostics))
    class(out) <- "ConScapeResults"
  } else {
    out <- make_result_shell()

    if (isTRUE(single_rast)) {
      rasters <- lapply(output_specs, read_surface_dir)
      names(rasters) <- vapply(output_specs, `[[`, character(1), "layer")

      ## determine original (pre-extension) extent
      orig_ext <- NULL
      if (inherits(hab_target, "SpatRaster")) {
        orig_ext <- terra::ext(hab_target)
      } else if (inherits(hab_src, "SpatRaster")) {
        orig_ext <- terra::ext(hab_src)
      } else if (inherits(mov_prob, "SpatRaster")) {
        orig_ext <- terra::ext(mov_prob)
      }

      if (!is.null(orig_ext)) {
        rasters <- lapply(rasters, terra::crop, y = orig_ext)
      }

      if (inherits(mov_prob, "SpatRaster")) {
        rasters <- lapply(rasters, function(x) {
          terra::crs(x) <- terra::crs(mov_prob)
          x
        })
      }

      out <- terra::rast(rasters)
      names(out) <- names(rasters)
      # Without tile_trim, terra::crop() returns layers that still point at the
      # .asc files in out_dir, and a later run that clears out_dir would delete
      # them. Write the result to a temporary GeoTIFF for the session, as
      # mosaic_conscape() does, so it no longer depends on out_dir. FLT8S
      # stores the values exactly as they were read.
      out <- terra::writeRaster(
        out,
        tempfile("conscape-untiled-result-", fileext = ".tif"),
        wopt = list(datatype = "FLT8S")
      )
      names(out) <- names(rasters)
      attr(out, "ConScapeRtools_diagnostics") <- run_diagnostics
    }
  }

  # juliaEval("GC.gc()")
  gc()
  return(out)
} ## End function

#' @importFrom utils setTxtProgressBar txtProgressBar
#' @importFrom future.apply future_lapply
NULL

cs_par.func <- function(i,
                        .jl_home,
                        .hab_target,
                        .hab_src,
                        .mov_prob,
                        .src_dir,
                        .mov_dir,
                        .target_dir,
                        .out_dir,
                        .landmark,
                        .theta,
                        .exp_d,
                        .NA_val,
                        .metrics,
                        .connectivity_function,
                        .cost_function,
                        .sensitivity_wrt,
                        .sensitivity_method,
                        .sensitivity_landscape_measure,
                        .sensitivity_unitless,
                        .sensitivity_one_out_of,
                        .sensitivity_diagvalue,
                        .sensitivity_target_equal_source,
                        .sensitivity_require_landmark_one){
  iter <- paste0('-iter_', i)
  invisible({cs_out <- juliaCall_conscape('conscape',
                                          .src_dir, .mov_dir, .target_dir, .out_dir,
                                          .hab_target[i], .hab_src[i], .mov_prob[i],
                                          .landmark, .theta, .exp_d, .NA_val, iter,
                                          .metrics, .connectivity_function, .cost_function,
                                          .sensitivity_wrt, .sensitivity_method,
                                          .sensitivity_landscape_measure,
                                          .sensitivity_unitless, .sensitivity_one_out_of,
                                          .sensitivity_diagvalue,
                                          .sensitivity_target_equal_source,
                                          .sensitivity_require_landmark_one)})
  # juliaEval("GC.gc()")
}
