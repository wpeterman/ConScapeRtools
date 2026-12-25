#' Mosaic ConScape tiles into a single raster
#'
#' @description
#' `mosaic_conscape()` reassembles one folder of tile outputs into a single
#' `SpatRaster`. [run_conscape()] calls it for every output layer when
#' `mosaic = TRUE`. Call it yourself after `run_conscape(mosaic = FALSE)`, or
#' to reassemble tiles with a different mask.
#'
#' @param out_dir Folder that holds the tiles of one output layer. For results
#'   from [run_conscape()], use an entry of `result$outdirs`, such as
#'   `result$outdirs$fcon`. Every `.asc` and `.tif` file directly inside the
#'   folder is treated as a tile of that layer.
#' @param mask Optional single-layer `SpatRaster` that marks the cells to
#'   report, usually the mask written by [conscape_prep()]
#'   (`file.path(prep$asc_dir, "mask", "mask.asc")`). The reassembled raster
#'   is multiplied by the mask, so mask cells of 0 become 0 and `NA` cells
#'   become `NA`. Default `NULL` applies no mask.
#' @param tile_trim Buffer width in map units. Use the `tile_trim` stored in
#'   the object returned by [conscape_prep()], which records the effective
#'   width after rounding. The buffer is removed from each tile before
#'   combining for `method = "mosaic"` and `method = "merge"`, and kept for
#'   `method = "sum"`.
#' @param method How to combine tiles:
#'
#'   * `"sum"` (default) adds tile values cell by cell, treating `NA` and other
#'     non-finite values as 0. Use it for connected habitat and betweenness
#'     from tiles built with `target_mode = "center"`, the default in
#'     [conscape_prep()].
#'   * `"mosaic"` trims the buffer from each tile and averages any cells that
#'     still overlap. Use it for tiles built with `target_mode = "full"`, and
#'     for criticality and sensitivity layers.
#'   * `"merge"` trims the buffer and fills each cell from the first tile that
#'     has a value there. It is mainly useful for checking tiles or for tiles
#'     that do not overlap.
#'
#'   [run_conscape()] records the right method for each layer in
#'   `result$diagnostics$mosaic_method`.
#' @param crs Optional coordinate reference system for the result, given as
#'   an EPSG string (for example `"EPSG:32617"`), a PROJ or WKT string, or the
#'   CRS of another `SpatRaster`. Default `NULL` keeps the CRS of the first
#'   tile.
#' @param chunk_size Positive integer giving the most tiles combined in one
#'   step. Larger groups are combined in rounds through temporary
#'   double-precision files. Smaller values use less memory and more
#'   temporary files. A value of 1 combines tiles in pairs. Default `64L`.
#'
#' @details
#' # Why the methods differ
#'
#' The right method follows from how each tile's problem was posed.
#'
#' Under `target_mode = "center"`, every cell is a target in exactly one
#' tile. Each tile output holds the contribution of that tile's center
#' targets, including contributions that fall on its buffer cells. Adding the
#' tiles, buffers included, recovers the full source-to-target sums except for
#' movement that would have left the buffer. Trimming would discard part of
#' those sums, so `"sum"` keeps the buffers.
#'
#' Under `target_mode = "full"`, each tile output is a complete local
#' estimate, and the estimates are least reliable near the tile edge.
#' `"mosaic"` and `"merge"` therefore trim `tile_trim` from every side before
#' combining. With the `tile_trim` stored in the prep object, the trimmed
#' tiles are exactly the tile centers, which do not overlap, so each cell
#' takes its value from the tile whose center contains it. The trim is capped
#' below half the tile width and height so that no tile disappears.
#' Criticality and sensitivity layers describe changes in a tile-wide summary
#' rather than partial sums, so they also use `"mosaic"`.
#'
#' # Masking
#'
#' When `mask` is supplied, the function checks that the coordinate reference
#' systems agree, brings the result onto the mask grid (cropping first and
#' resampling with nearest neighbor only if needed), and multiplies by the
#' mask. [run_conscape()] converts the zeros in the prep mask to `NA` before
#' calling this function, so its rasters are `NA` outside habitat.
#'
#' @return
#' A single-layer `SpatRaster` covering all tiles. It is stored in a temporary
#' GeoTIFF that lasts for the current R session, so save it with
#' [terra::writeRaster()] in a folder outside the tile and run folders.
#'
#' **How to read the output.** Values have the units of the layer that was
#' reassembled. With `method = "sum"`, every cell reflects all tiles whose
#' targets it can reach, so the raster is directly comparable with an untiled
#' run. Check for seams along tile edges: visible lines usually mean the
#' buffer is too narrow or the wrong `method` was used.
#'
#' @export
#' @examples
#' # Reassemble one tiny tile written to a temporary folder.
#' tile_dir <- tempfile("conscape-output-")
#' dir.create(tile_dir)
#' tile <- terra::rast(nrows = 3, ncols = 3)
#' terra::values(tile) <- seq_len(terra::ncell(tile))
#' terra::writeRaster(tile, file.path(tile_dir, "tile.asc"), overwrite = TRUE)
#' combined <- mosaic_conscape(tile_dir, tile_trim = 0, method = "merge")
#' combined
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
#'
#' td <- tile_design(r_mov    = affinity,
#'                   r_target = habitat,
#'                   max_d    = 7000,
#'                   theta    = 0.1,
#'                   jl_home  = jl_home,
#'                   landmark = 5L)
#'
#' analysis_dir <- file.path(tempdir(), "conscape_analysis")
#' tile_dir <- file.path(analysis_dir, "tiles")
#' run_dir <- file.path(analysis_dir, "run")
#'
#' prep <- conscape_prep(tile_d    = td$tile_d,
#'                       tile_trim = td$tile_trim,
#'                       asc_dir   = tile_dir,
#'                       r_target  = habitat,
#'                       r_mov     = affinity,
#'                       r_src     = habitat,
#'                       clear_dir = TRUE,
#'                       landmark  = td$landmark)
#'
#' cs_res <- run_conscape(conscape_prep  = prep,
#'                        out_dir        = run_dir,
#'                        theta          = td$theta,
#'                        distance_scale = td$distance_scale,
#'                        jl_home        = jl_home,
#'                        mosaic         = FALSE)
#'
#' ## Manually reassemble one layer using run_conscape()'s recorded method.
#' mask <- terra::rast(file.path(prep$asc_dir, "mask", "mask.asc"))
#' cs_btwn <- mosaic_conscape(out_dir   = cs_res$outdirs$btwn,
#'                            mask      = mask,
#'                            tile_trim = prep$tile_trim,
#'                            method    = cs_res$diagnostics$mosaic_method[["btwn"]],
#'                            crs       = terra::crs(habitat))
#' cs_fcon <- mosaic_conscape(out_dir   = cs_res$outdirs$fcon,
#'                            mask      = mask,
#'                            tile_trim = prep$tile_trim,
#'                            method    = cs_res$diagnostics$mosaic_method[["fcon"]],
#'                            crs       = terra::crs(habitat))
#' terra::plot(c(cs_btwn, cs_fcon))
#' }
#' @seealso [conscape_prep()], [run_conscape()], and
#'   `vignette("v03-validation-performance", package = "ConScapeRtools")`
#'   for manual reassembly and checks of tiled results.
#' @author Bill Peterman
#' @importFrom terra merge


mosaic_conscape <- function(out_dir,
                            mask = NULL,
                            tile_trim,
                            method = c("sum", "mosaic", "merge"),
                            crs = NULL,
                            chunk_size = 64L) {
  method <- match.arg(method)

  # Validate the layer directory and reduction controls.
  if (!is.character(out_dir) || length(out_dir) != 1L || is.na(out_dir) ||
      !nzchar(out_dir) || !dir.exists(out_dir)) {
    stop("out_dir must be an existing directory containing one output layer", call. = FALSE)
  }
  if (!is.numeric(tile_trim) || length(tile_trim) != 1L ||
      is.na(tile_trim) || !is.finite(tile_trim) || tile_trim < 0) {
    stop("tile_trim must be a single non-negative numeric value", call. = FALSE)
  }
  if (!is.numeric(chunk_size) || length(chunk_size) != 1L ||
      is.na(chunk_size) || !is.finite(chunk_size) || chunk_size < 1 ||
      chunk_size != floor(chunk_size) || chunk_size > .Machine$integer.max) {
    stop("chunk_size must be a single positive integer", call. = FALSE)
  }
  chunk_size <- as.integer(chunk_size)

  # List all raster files
  tile_files <- list.files(out_dir, pattern = "\\.asc$|\\.tif$", full.names = TRUE)
  if (length(tile_files) == 0) {
    stop("No raster files found in out_dir", call. = FALSE)
  }

  first_tile <- terra::rast(tile_files[1])
  if (!is.null(mask) && (!inherits(mask, "SpatRaster") || terra::nlyr(mask) != 1L)) {
    stop("mask must be a single-layer SpatRaster", call. = FALSE)
  }

  # Trimming semantics depend on the reduction method.
  #
  # `mosaic` (mean) and `merge`: each tile has full-buffered output and
  # overlapping tiles produce redundant estimates of the same per-cell value.
  # Trimming the buffer keeps only the interior cells the tile is most
  # confident about and avoids the seam where buffered neighbors disagree.
  #
  # `sum`: per-tile output values in the buffer region are NOT redundant
  # estimates of the same quantity. With `target_mode = "center"`, each
  # buffer cell's fcon/btwn value represents that cell's contribution to its
  # tile's *center* targets via the RSP. Different tiles compute disjoint
  # contributions (because centers tile the landscape), so to recover the
  # untiled per-cell sum we must sum *every* per-tile contribution,
  # including buffer-cell contributions from neighboring tiles. Trimming
  # would discard those contributions, leaving each cell with only its own
  # tile's contribution. We therefore set the effective trim to zero for
  # the sum reduction.
  effective_tile_trim <- if (identical(method, "sum")) 0 else tile_trim
  if (effective_tile_trim > 0) {
    resx <- terra::res(first_tile)[1]
    resy <- terra::res(first_tile)[2]
    trim_cols <- round(effective_tile_trim / resx)
    trim_rows <- round(effective_tile_trim / resy)
  } else {
    trim_cols <- 0L
    trim_rows <- 0L
  }

  read_tile <- function(file, trim = TRUE) {
    x <- terra::rast(file)
    if (terra::nlyr(x) != 1L || !terra::same.crs(first_tile, x) ||
        !isTRUE(all.equal(terra::res(first_tile), terra::res(x))) ||
        !isTRUE(all.equal(terra::origin(first_tile), terra::origin(x)))) {
      stop("Tiles must be single-layer rasters with matching CRS, resolution, and grid origin.",
           call. = FALSE)
    }
    if (isTRUE(trim) && (trim_cols > 0L || trim_rows > 0L)) {
      e   <- terra::ext(x)
      rx  <- terra::res(x)[1]
      ry  <- terra::res(x)[2]
      nc  <- ncol(x)
      nr  <- nrow(x)

      # cap trim so we never remove more than half the tile
      tc <- min(trim_cols, floor((nc - 1L) / 2))
      tr <- min(trim_rows, floor((nr - 1L) / 2))

      if (tc <= 0 && tr <= 0) {
        return(x)
      }

      ext_trim <- terra::ext(
        e$xmin + tc * rx,
        e$xmax - tc * rx,
        e$ymin + tr * ry,
        e$ymax - tr * ry
      )
      x <- terra::crop(x, ext_trim)
    }
    x
  }

  # Keep only bounded batches of file-backed rasters. Intermediates use doubles
  # so chunking does not silently round contributions to 32-bit floats.
  tmp_dir <- tempfile("conscape-mosaic-")
  dir.create(tmp_dir)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)
  temp_raster <- function() tempfile(tmpdir = tmp_dir, fileext = ".tif")
  wopt <- list(datatype = "FLT8S")
  fan_in <- max(2L, chunk_size)

  combine <- function(files, fun, trim = FALSE) {
    layers <- lapply(files, read_tile, trim = trim)
    if (identical(fun, "merge")) {
      terra::merge(terra::sprc(layers), filename = temp_raster(), wopt = wopt)
    } else {
      terra::mosaic(terra::sprc(layers), fun = fun,
                    filename = temp_raster(), wopt = wopt)
    }
  }
  reduce_files <- function(files, fun) {
    while (length(files) > 1L) {
      groups <- split(files, ceiling(seq_along(files) / fan_in))
      files <- vapply(groups, function(group) {
        if (length(group) == 1L) return(group)
        terra::sources(combine(group, fun))[1L]
      }, character(1))
    }
    terra::rast(files[[1L]])
  }

  groups <- split(tile_files, ceiling(seq_along(tile_files) / fan_in))
  sums <- counts <- character(length(groups))
  for (i in seq_along(groups)) {
    if (method == "merge") {
      part <- combine(groups[[i]], "merge", trim = TRUE)
    } else {
      layers <- lapply(groups[[i]], read_tile)
      # Let terra keep small groups in memory. Cap the combined size of
      # cleaned cells at 8 MiB before forcing per-tile files. Batch results
      # always go to disk, regardless of the number of input groups.
      small <- sum(vapply(layers, terra::ncell, numeric(1))) <= 1024^2
      scratch <- function() if (small) "" else temp_raster()
      clean <- lapply(layers, function(x) {
        valid <- if (method == "sum") is.finite(x) else !is.na(x)
        terra::ifel(valid, x, 0, filename = scratch(), wopt = wopt)
      })
      part <- terra::mosaic(terra::sprc(clean), fun = "sum",
                            filename = temp_raster(), wopt = wopt)
      if (method == "mosaic") {
        present <- lapply(layers, function(x) {
          terra::ifel(is.na(x), 0, 1, filename = scratch(), wopt = wopt)
        })
        count <- terra::mosaic(terra::sprc(present), fun = "sum",
                               filename = temp_raster(), wopt = wopt)
        counts[i] <- terra::sources(count)[1L]
      }
    }
    sums[i] <- terra::sources(part)[1L]
  }
  r_out <- reduce_files(sums, if (method == "merge") "merge" else "sum")
  if (method == "mosaic") {
    count <- reduce_files(counts, "sum")
    r_out <- terra::ifel(count > 0, r_out / count, NA,
                         filename = temp_raster(), wopt = wopt)
  }

  # Apply CRS if provided
  if (!is.null(crs)) terra::crs(r_out) <- crs

  # Apply mask if provided
  # if (!is.null(mask)) r_out <- r_out * mask
  if (!is.null(mask)) {

    # Ensure same CRS when both rasters carry a non-empty CRS.
    mask_crs <- terra::crs(mask)
    out_crs <- terra::crs(r_out)
    has_mask_crs <- !is.null(mask_crs) && length(mask_crs) == 1L && !is.na(mask_crs) && nzchar(mask_crs)
    has_out_crs <- !is.null(out_crs) && length(out_crs) == 1L && !is.na(out_crs) && nzchar(out_crs)
    if (has_mask_crs && has_out_crs && !terra::same.crs(mask, r_out)) {
      stop("CRS of mask and r_out differ")
    }
    if (has_mask_crs && !has_out_crs) terra::crs(r_out) <- mask_crs
    if (!has_mask_crs && has_out_crs) terra::crs(mask) <- out_crs
    if (!has_mask_crs && !has_out_crs) {
      terra::crs(r_out) <- ""
      terra::crs(mask) <- ""
    }

    # If extents/resolutions differ slightly, bring r_out onto the mask grid
    same_geom <- isTRUE(all.equal(terra::ext(r_out), terra::ext(mask))) &&
      isTRUE(all.equal(terra::res(r_out), terra::res(mask)))

    if (!same_geom) {
      # try to bring r_out onto mask grid
      r_out <- terra::crop(r_out, mask)
      same_geom <- isTRUE(all.equal(terra::ext(r_out), terra::ext(mask))) &&
        isTRUE(all.equal(terra::res(r_out), terra::res(mask)))

      if (!same_geom) {
        # last resort: resample r_out to mask grid
        r_out <- terra::resample(r_out, mask, method = "near")
      }
    }

    # Now extents & res match, safe to multiply or use terra::mask()
    r_out <- r_out * mask
    # r_out <- mask(r_out, mask, maskvalues = 0, updatevalue = NA)
  }


  # Clean names
  names(r_out) <- sub("-.*", "", names(r_out))
  # The returned raster must not reference files removed by on.exit(). Let terra
  # manage this final backing file for the remainder of the R session.
  terra::writeRaster(r_out, tempfile("conscape-mosaic-result-", fileext = ".tif"),
                      wopt = wopt)
}
