#' Prepare rasters and tiles for `run_conscape()`
#'
#' @description
#' `conscape_prep()` is the step between designing tiles and running ConScape.
#' It:
#'
#' 1. checks that the target, source, and movement rasters share one grid;
#' 2. divides the landscape into tiles whose edges fall on the
#'    coarse-graining grid;
#' 3. crops every raster to the same buffered tiles and writes each tile as an
#'    ESRI ASCII (`.asc`) file; and
#' 4. writes a habitat mask that [run_conscape()] and [mosaic_conscape()] use
#'    when they reassemble the outputs.
#'
#' Pass the returned object straight to [run_conscape()].
#'
#' @param tile_d Width of each tile center, in map units (for example,
#'   meters). The center is the part of a tile whose cells act as targets
#'   under `target_mode = "center"` and whose output is kept under
#'   `target_mode = "full"`. The width is converted to cells and rounded up to
#'   a multiple of `landmark`, so the effective width can be slightly larger
#'   than requested. Use the value from [tile_design()] or [window_design()].
#'   Not needed when you supply `centersize` and `buffer`.
#' @param tile_trim Minimum buffer width added to every side of a tile center,
#'   in map units. The buffer lets paths leave the center, so cells near a tile
#'   edge keep their connections to the surrounding landscape. The width is
#'   converted to cells and rounded up to a multiple of `landmark`, so the
#'   effective buffer can be wider than requested. When `landmark` is 2 or
#'   more, the buffer is at least `landmark` cells wide, even with
#'   `tile_trim = 0`. The returned `tile_trim` records the effective width.
#'   Not needed when you supply `centersize` and `buffer`.
#' @param asc_dir Directory where the tiles, mask, and tile outlines are
#'   written. Default `NULL` creates a new folder under [tempdir()]. Treat this
#'   folder as disposable working space and keep data, model objects, and
#'   final results elsewhere.
#' @param r_target Single-layer `SpatRaster` of target qualities: how valuable
#'   each cell is as a destination for movement. Usually habitat quality or
#'   suitability, and often the same raster as `r_src`. Cells below
#'   `target_threshold` are removed from the target tiles.
#' @param r_mov Single-layer `SpatRaster` of affinities: how easily an
#'   individual moves from a cell to its neighbors (higher values mean easier
#'   movement). ConScape converts it to a movement graph with
#'   `ConScape.graph_matrix_from_raster()`. Do not supply resistance or cost
#'   values; convert them to affinities first (for example, `1 / resistance`).
#' @param r_src Single-layer `SpatRaster` of source qualities: how much each
#'   cell contributes as a starting point for movement. Often the same raster
#'   as `r_target`.
#' @param target_threshold Minimum target quality, in the units of `r_target`,
#'   for a cell to count as habitat. Cells below it are set to `NA` in the
#'   target tiles and coded 0 in the mask. Default `0` keeps every
#'   non-negative cell.
#' @param clear_dir Logical. If `TRUE`, delete everything inside `asc_dir`
#'   before writing tiles. Default `FALSE` stops with an error when `asc_dir`
#'   already contains files, which protects existing work.
#' @param landmark Positive integer giving the width, in cells, of the
#'   coarse-graining window that ConScape uses to place landmarks (the `npix`
#'   argument of `ConScape.coarse_graining()`). Tile widths and buffers are
#'   rounded to multiples of this value so landmarks fall on one grid across
#'   tiles. Larger values reduce computation but coarsen the target and
#'   source representation. Use `1L` for no coarse graining. Default `10L`.
#'   Use the same value you used in [tile_design()].
#' @param progress Logical. If `TRUE` (default), print progress messages and a
#'   progress bar while tiles are written.
#' @param centersize,buffer Optional alternative to `tile_d` and `tile_trim`.
#'   `centersize` is the tile center width and `buffer` the buffer width on
#'   each side, given in cells by default (see `window_units`). Supply both or
#'   neither. When supplied, they replace `tile_d` and `tile_trim` and are
#'   rounded the same way, so check the returned `centersize` and `buffer`
#'   for the widths actually built.
#' @param window_units Units for `centersize` and `buffer`: `"cells"`
#'   (default) or `"map"` (map units).
#' @param target_mode Which cells in a buffered tile act as targets when
#'   ConScape solves that tile.
#'
#'   * `"center"` keeps only the center cells as targets. Source qualities and
#'     affinities stay in place across the full buffered tile. Tile centers do
#'     not overlap, so every cell is a target in exactly one tile, and
#'     [run_conscape()] adds the tile outputs together (`method = "sum"` in
#'     [mosaic_conscape()]). The sum matches an untiled run except for
#'     movement that would have left the buffer (truncation error). Check that
#'     error on a representative landscape with
#'     `vignette("v03-validation-performance", package = "ConScapeRtools")`.
#'   * `"full"` keeps every cell in the buffered tile as a target. Each tile
#'     then produces its own complete surface, and [run_conscape()] keeps the
#'     center of each tile (`method = "mosaic"`). Targets outside the buffer
#'     are missing from every tile, so this is an approximation whose error
#'     can be positive or negative. Sensitivity and criticality outputs
#'     require this mode.
#'   * `"auto"` (default) selects `"center"`.
#'
#' @details
#' # Input requirements
#'
#' `r_target`, `r_mov`, and `r_src` must be single-layer rasters with the same
#' extent, resolution, and coordinate reference system. The ASCII files that
#' ConScape reads require square cells. These checks run before anything in
#' `asc_dir` is removed.
#'
#' The argument names follow the original ConScapeRtools workflow. The
#' returned `input_slots` element records the matching ConScape names:
#' `r_target` supplies `target_qualities`, `r_src` supplies
#' `source_qualities`, and `r_mov` supplies the `affinities` used to build the
#' movement graph. See [conscape_api_slots()] for the full mapping.
#'
#' # How tiles are built
#'
#' Tiles are designed once from the thresholded target raster, and the same
#' geometry is applied to all three rasters. Each tile center is
#' `ceiling(tile_d / res)` cells wide, rounded up to a multiple of `landmark`
#' (and never narrower than `landmark`). Each buffer is
#' `ceiling(tile_trim / res)` cells wide, raised to at least
#' `floor(landmark / 2)`, and then rounded up to a multiple of `landmark`. A
#' buffered tile is therefore the center width plus twice the buffer width.
#' Tiles at the raster edge are padded with `NA` cells. A tile is written only
#' when it has finite source and movement cells and at least one usable
#' target (a positive center target under `"center"`, or any finite target
#' under `"full"`).
#'
#' # The habitat mask
#'
#' `mask.asc`, written to `file.path(asc_dir, "mask")`, holds 1 where
#' `r_target >= target_threshold` and 0 elsewhere, including `NA` target
#' cells. When [run_conscape()] reassembles the tiles, it sets every cell
#' where the mask is 0 to `NA`, even cells with positive source quality. To
#' report those cells, call `run_conscape(mosaic = FALSE)` and reassemble the
#' tiles with [mosaic_conscape()] without a mask.
#'
#' Because `clear_dir = TRUE` deletes everything inside `asc_dir`, store run
#' outputs and other files in sibling folders rather than inside it.
#'
#' @return
#' An object of class `"ConScapeRtools_prep"`: a named list with these
#' elements.
#'
#' * `cs_tiles`: `SpatVector` of tile center polygons for the tiles that were
#'   written. The same outlines are saved as `tiles.shp` in `asc_dir`.
#' * `tile_num`: integer IDs of the written tiles.
#' * `asc_dir`: path to the tile folder.
#' * `src`, `target`, `mov`: subfolders that hold the source, target, and
#'   movement tiles.
#' * `tile_trim`: effective buffer width in map units, after rounding. Pass
#'   this value to [mosaic_conscape()] when you reassemble tiles yourself.
#' * `landmark`: the coarse-graining window width, in cells.
#' * `target_mode`: the resolved target mode, `"center"` or `"full"`.
#' * `centersize`, `buffer`: effective center and buffer widths, in cells,
#'   after rounding. Tiles at the raster edge can have smaller centers.
#' * `window_units`: the units requested for `centersize` and `buffer`.
#' * `tile_d`: effective center width in map units, after rounding.
#' * `target_threshold`: the habitat cutoff that was applied.
#' * `tile_diagnostics`: a data frame with one row per planned tile. Columns
#'   `idx`, `file`, `nrow`, `ncol`, `ncell`, and `target_mode` describe the
#'   tile. The `n_finite_*` and `n_positive_*` columns count finite and
#'   positive cells in the buffered target, source, and movement tiles. The
#'   `*_output_target` columns count the targets ConScape solves for, which
#'   are only the center cells under `"center"`. `written` is `FALSE` for
#'   tiles that were skipped.
#' * `input_slots`: the tile folders that supply ConScape's
#'   `target_qualities`, `source_qualities`, and `affinities`.
#'
#' **How to read the output.** Printing the object reports the number of
#' tiles, `landmark`, the effective `tile_trim`, and the tile folder.
#' `summary()` adds the number of skipped tiles and the subfolder paths.
#' Compare `tile_d` and `tile_trim` with the values you requested to see
#' how much rounding changed them. In `tile_diagnostics`, compare
#' `n_positive_target` with
#' `n_positive_output_target`: under `"center"` mode the second count is
#' smaller, and that reduction is the source of the time saved.
#' [conscape_efficiency_assessment()] summarizes these counts across designs.
#'
#' @export
#' @examples
#' # A tiny landscape that runs in a fraction of a second.
#' target <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 4,
#'                       ymin = 0, ymax = 4)
#' terra::values(target) <- 1
#' affinity <- target
#' prep_example <- conscape_prep(
#'   tile_d = 2,
#'   tile_trim = 0,
#'   asc_dir = tempfile("conscape-tiles-"),
#'   r_target = target,
#'   r_mov = affinity,
#'   r_src = target,
#'   clear_dir = TRUE,
#'   landmark = 1L,
#'   progress = FALSE
#' )
#' prep_example
#' summary(prep_example)
#'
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
#' jl_home <- "/path/to/julia/bin"
#' analysis_dir <- file.path(tempdir(), "conscape_analysis")
#' tile_dir <- file.path(analysis_dir, "tiles")
#' run_dir <- file.path(analysis_dir, "run")
#'
#' ## Calibrate tile and decay parameters
#' td <- tile_design(r_mov    = affinity,
#'                   r_target = habitat,
#'                   max_d    = 7000,
#'                   theta    = 0.1,
#'                   jl_home  = jl_home,
#'                   landmark = 5L)
#'
#' ## Prepare tiled rasters
#' prep <- conscape_prep(tile_d    = td$tile_d,
#'                       tile_trim = td$tile_trim,
#'                       asc_dir   = tile_dir,
#'                       r_target  = habitat,
#'                       r_mov     = affinity,
#'                       r_src     = habitat,
#'                       clear_dir = TRUE,
#'                       landmark  = td$landmark)
#'
#' ## Run ConScape on tiles
#' cs_res <- run_conscape(conscape_prep  = prep,
#'                        out_dir        = run_dir,
#'                        theta          = td$theta,
#'                        distance_scale = td$distance_scale,
#'                        jl_home        = jl_home)
#' }
#'
#' @seealso [tile_design()] and [window_design()] for choosing `tile_d` and
#'   `tile_trim`; [run_conscape()] for the next step; [mosaic_conscape()] for
#'   manual reassembly; [conscape_efficiency_assessment()] for comparing
#'   designs. The tiling workflow is explained in
#'   `vignette("v02-tile-design", package = "ConScapeRtools")`.
#' @author Bill Peterman

#' @importFrom terra writeVector getGDALconfig setGDALconfig
#' @importFrom utils txtProgressBar setTxtProgressBar

conscape_prep <- function(tile_d = NULL,
                          tile_trim = NULL,
                          asc_dir = NULL,
                          r_target,
                          r_mov,
                          r_src,
                          target_threshold = 0,
                          clear_dir = FALSE,
                          landmark = 10L,
                          progress = TRUE,
                          centersize = NULL,
                          buffer = NULL,
                          window_units = c("cells", "map"),
                          target_mode = c("auto", "full", "center")) {

  old_pam <- unname(terra::getGDALconfig("GDAL_PAM_ENABLED"))
  if (!length(old_pam)) old_pam <- ""
  on.exit(
    terra::setGDALconfig("GDAL_PAM_ENABLED", old_pam),
    add = TRUE
  )
  terra::setGDALconfig("GDAL_PAM_ENABLED", "FALSE")

  window_units <- match.arg(window_units)
  target_mode <- match.arg(target_mode)

  ## ----- basic checks: extents and resolutions -----
  rasters <- list(r_target = r_target, r_mov = r_mov, r_src = r_src)
  validate_conscape_rasters(rasters)
  validate_nonnegative_scalar(target_threshold, "target_threshold")
  if (!is.numeric(landmark) || length(landmark) != 1L || is.na(landmark) ||
      !is.finite(landmark) || landmark < 1 || landmark > .Machine$integer.max ||
      landmark != floor(landmark)) {
    stop("landmark must be a positive integer.", call. = FALSE)
  }
  for (flag in list(clear_dir = clear_dir, progress = progress)) {
    if (!is.logical(flag) || length(flag) != 1L || is.na(flag)) {
      stop("clear_dir and progress must be TRUE or FALSE.", call. = FALSE)
    }
  }

  resx <- terra::res(r_target)[1]

  using_window_args <- !is.null(centersize) || !is.null(buffer)
  if (using_window_args) {
    if (is.null(centersize) || is.null(buffer)) {
      stop("Supply both centersize and buffer, or supply neither.", call. = FALSE)
    }
    if (!is.numeric(centersize) || length(centersize) != 1L ||
        is.na(centersize) || !is.finite(centersize) || centersize <= 0) {
      stop("centersize must be a single positive numeric value.", call. = FALSE)
    }
    if (!is.numeric(buffer) || length(buffer) != 1L ||
        is.na(buffer) || !is.finite(buffer) || buffer < 0) {
      stop("buffer must be a single non-negative numeric value.", call. = FALSE)
    }
    if (identical(window_units, "cells")) {
      tile_d <- centersize * resx
      tile_trim <- buffer * resx
    } else {
      tile_d <- centersize
      tile_trim <- buffer
    }
    if (identical(target_mode, "auto")) target_mode <- "center"
  } else {
    if (is.null(tile_d) || is.null(tile_trim)) {
      stop("Supply tile_d and tile_trim, or supply centersize and buffer.", call. = FALSE)
    }
    # In tile_d/tile_trim mode, the user has not explicitly chosen a windowing
    # scheme. We derive centersize/buffer from tile_d/tile_trim so center mode
    # has well-defined geometry, then default to "center". Users who depend on
    # the legacy mean-mosaic behavior can opt in with target_mode = "full".
    if (identical(target_mode, "auto")) target_mode <- "center"
  }

  if (!is.numeric(tile_d) || length(tile_d) != 1L || is.na(tile_d) || !is.finite(tile_d) || tile_d <= 0) {
    stop("tile_d must be a single positive numeric value.", call. = FALSE)
  }
  if (!is.numeric(tile_trim) || length(tile_trim) != 1L || is.na(tile_trim) || !is.finite(tile_trim) || tile_trim < 0) {
    stop("tile_trim must be a single non-negative numeric value.", call. = FALSE)
  }

  ## ----- set up asc_dir and (optionally) clear it -----
  if (is.null(asc_dir)) {
    asc_dir <- tempfile("conscape-prep-")
  }
  validate_conscape_output_dir(asc_dir, clear_dir, conscape_input_sources(rasters))
  if (!dir.exists(asc_dir)) dir.create(asc_dir, recursive = TRUE)
  asc_dir <- normalizePath(asc_dir, mustWork = TRUE)

  # Never expand wildcard characters (including brackets) in a user's path.
  if (clear_dir) {
    contents <- list.files(asc_dir, all.files = TRUE, no.. = TRUE, full.names = TRUE)
    if (length(contents) && unlink(contents, recursive = TRUE, force = TRUE, expand = FALSE) != 0L) {
      stop("Could not clear asc_dir. Check permissions or open files.", call. = FALSE)
    }
  }

  ## ----- create and write mask (this is what run_conscape expects) -----

  # binary mask based on target_threshold
  t_mask <- terra::ifel(is.na(r_target) | r_target < target_threshold, 0, 1)

  mask_dir <- file.path(asc_dir, "mask")
  if (!dir.exists(mask_dir)) dir.create(mask_dir, recursive = TRUE)

  terra::writeRaster(
    t_mask,
    filename = file.path(mask_dir, "mask.asc"),
    overwrite = TRUE,
    NAflag   = -9999
  )

  ## also apply threshold to r_target for tiling
  r_target_thr <- r_target
  r_target_thr[r_target_thr < target_threshold] <- NA

  ## ----- design tiles (npix / landmark aligned) -----
  if (progress) cat("Designing tiles...\n")
  tile_design <- make_tiles(r_target_thr,
                            tile_d    = tile_d,
                            tile_trim = tile_trim,
                            landmark  = landmark)

  tmp <- ensure_tile_id(tile_design$cs_tiles, id_col = NULL)
  tile_design$cs_tiles <- tmp$cs_tiles

  ## ----- tile all rasters with the same design -----
  if (progress) cat("Writing matched tile triplets...\n")
  tile_triplets <- tile_rast_triplets(
    r_target = r_target_thr,
    r_mov = r_mov,
    r_src = r_src,
    tiles = tile_design,
    root_dir = asc_dir,
    clear_dir = TRUE,
    progress = progress,
    target_mode = target_mode
  )

  if (progress) cat("\nValidating tiles...\n")
  # Ensure a stable sequential id exists (optional but helpful for tracking)
  if (!("tile_id" %in% names(tile_design$cs_tiles))) {
    tile_design$cs_tiles$tile_id <- seq_len(nrow(tile_design$cs_tiles))
  }

  val <- list(
    ok_idx = tile_triplets$ok_idx,
    bad_idx = tile_triplets$bad_idx,
    bad_files = tile_triplets$bad_files
  )
  if (length(val$ok_idx) == 0L) {
    stop("No valid ConScape tile triplets were written.", call. = FALSE)
  }
  if (progress) {
    message(sprintf("Tile validation: %d written, %d skipped (no usable cells)",
                    length(val$ok_idx), length(val$bad_idx)))
  }

  # Subset polygons by row index, not filename-derived IDs
  tile_design$cs_tiles <- tile_design$cs_tiles[val$ok_idx, , drop = FALSE]
  tile_design$tile_num <- tile_design$tile_num[val$ok_idx]

  ## ----- write tile polygons for reference -----
  terra::writeVector(tile_design$cs_tiles,
                     file.path(asc_dir, "tiles.shp"),
                     overwrite = TRUE)

  ## ----- return prep object -----
  out <- list(
    cs_tiles  = tile_design$cs_tiles,
    tile_num  = tile_design$tile_num,
    asc_dir   = asc_dir,
    src       = tile_triplets$src_dir,
    target    = tile_triplets$target_dir,
    mov       = tile_triplets$mov_dir,
    tile_trim = tile_design$tile_trim,   # map units, for mosaic_conscape
    landmark  = tile_design$landmark,
    target_mode = target_mode,
    centersize = as.integer(tile_design$tile_cells),
    buffer = as.integer(tile_design$overlap_cells),
    window_units = window_units,
    tile_d = tile_design$tile_width,
    target_threshold = target_threshold,
    tile_diagnostics = tile_triplets$diagnostics,
    input_slots = list(
      target_qualities = tile_triplets$target_dir,
      source_qualities = tile_triplets$src_dir,
      affinities = tile_triplets$mov_dir
    )
  )
  class(out) <- "ConScapeRtools_prep"
  out
}


