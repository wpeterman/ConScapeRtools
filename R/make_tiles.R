#' Compute landmark-aligned tile layout for a raster
#'
#' @description
#' Internal helper to design a regular grid of interior tiles for a
#' `SpatRaster`. Tile dimensions are expressed in map units but internally
#' converted to a number of cells that is a multiple of the landmark
#' coarse-grain window (`npix`). Tile origins are aligned to the original
#' raster grid so that ConScape landmark nodes line up across tiles and
#' with a full, untiled run.
#'
#' @param r `SpatRaster`. Raster to be partitioned into interior tiles.
#'   Must be in a projected coordinate reference system where the cell
#'   size is expressed in the same units as `tile_d` and `tile_trim`
#'   (typically meters). Non-square cells are allowed but only the
#'   x-resolution is used when computing tile sizes and overlap.
#' @param tile_d Numeric scalar giving the *target* interior tile width
#'   in map units (e.g., meters). The actual tile width in cells is
#'   computed as the smallest multiple of `landmark` (in cells) that is
#'   at least `tile_d / res(r)[1]`.
#' @param tile_trim Numeric scalar giving the minimum requested overlap
#'   width (in map units) to be available on each side of a tile before
#'   trimming. This is treated as a lower bound; the effective overlap
#'   may be larger to satisfy landmark alignment.
#' @param landmark Integer giving the number of pixels in the
#'   coarse-graining window (`npix`) used by ConScape. Tiles are sized
#'   and their overlaps are constrained to be multiples of this value so
#'   that coarse-grained nodes (landmarks) fall on consistent grid
#'   locations across tiles. Default is `10L`.
#'
#' @details
#' The function works entirely in cell space but keeps all calculations
#' anchored to the original raster grid:
#'
#' * The target tile width `tile_d` is converted to a raw number of
#'   cells (`tile_cells_raw = ceiling(tile_d / resx)`), then rounded *up*
#'   to the nearest multiple of `landmark`, with a minimum of
#'   `landmark` cells (`tile_cells`).
#' * Starting column and row indices are generated with
#'   `seq(1, ncol(r), by = tile_cells)` and
#'   `seq(1, nrow(r), by = tile_cells)`. The last tile in each row/column
#'   is truncated to the raster edge so that the union of tiles covers
#'   the full extent of `r`.
#' * For each tile, the interior extent is computed directly from
#'   `(cs, rs, ce, re)` and the raster origin, using `xmin(r)`, `ymax(r)`
#'   and the cell size. No padding or overlap is added at this step; the
#'   returned polygons describe only the interior region.
#'
#' Overlap for ConScape coarse-graining is summarized as follows:
#'
#' * `min_cells` is the minimum required overlap in cells:
#'   `floor(landmark / 2)` (half a coarse window on each side) and the
#'   user-requested `tile_trim` converted to cells are both honoured by
#'   taking their maximum.
#' * The actual overlap in cells (`overlap_cells`) is then rounded up to
#'   the nearest multiple of `landmark` so that landmark centers align
#'   across tiles.
#' * The effective overlap width in map units (`tile_trim` in the return
#'   list) is `overlap_cells * resx`. This value can differ from the
#'   user-supplied `tile_trim` but will always be at least as large.
#'
#' [conscape_prep()] passes the interior polygons to the internal matched
#' tile writer (`tile_rast_triplets()`), which builds extended tiles that
#' include the overlap on all sides. Those extended tiles are then sent to
#' ConScape, and
#' [mosaic_conscape()] later combines them using the same landmark-aligned
#' overlap. Sum reductions retain the overlap; mean and merge reductions trim
#' it before combining tiles.
#'
#' @return
#' A named list with components:
#'
#' \item{cs_tiles}{`SpatVector` of interior tile polygons covering the
#'   full extent of `r` without overlap.}
#' \item{tile_num}{Integer vector giving the tile index
#'   `seq_along(cs_tiles)`.}
#' \item{overlap_cells}{Integer giving the number of cells to use as
#'   overlap on each side of a tile (in both x and y directions). This
#'   is a multiple of `landmark`.}
#' \item{tile_cells}{Integer giving the interior tile width in cells.}
#' \item{tile_width}{Interior tile width in map units
#'   (`tile_cells * resx`).}
#' \item{tile_trim}{Effective overlap width in map units
#'   (`overlap_cells * resx`). This is the value that should be passed to
#'   [mosaic_conscape()] and stored in `"ConScapeRtools_prep"`.}
#' \item{landmark}{Integer; the landmark window size `npix` used for
#'   alignment and coarse-graining.}
#'
#' @keywords internal
#' @noRd
#' @author Bill Peterman

make_tiles <- function(r,
                       tile_d,
                       tile_trim,
                       landmark = 10L) {

  resx <- terra::res(r)[1]
  resy <- terra::res(r)[2]
  if (!isTRUE(all.equal(resx, resy))) {
    warning("Non-square cells; using x-resolution.")
  }

  layout <- tile_dimensions(resx, tile_d, tile_trim, landmark)
  tile_cells <- layout$tile_cells
  ncols <- ncol(r)
  nrows <- nrow(r)
  col_starts <- seq(1L, ncols, by = tile_cells)
  row_starts <- seq(1L, nrows, by = tile_cells)

  # Preserve column-major tile IDs and clockwise rings, including partial
  # edges. Build the vector once instead of creating a polygon per call.
  cs <- rep(col_starts, each = length(row_starts)) - 1
  rs <- rep(row_starts, times = length(col_starts)) - 1
  left <- terra::xmin(r) + cs * resx
  right <- terra::xmin(r) + pmin(cs + tile_cells, ncols) * resx
  top <- terra::ymax(r) - rs * resy
  bottom <- terra::ymax(r) - pmin(rs + tile_cells, nrows) * resy
  ids <- seq_along(cs)
  rings <- cbind(geom = rep(ids, each = 5L), part = 1,
                 x = as.vector(rbind(left, left, right, right, left)),
                 y = as.vector(rbind(bottom, top, top, bottom, bottom)))
  cs_tiles <- terra::vect(rings, type = "polygons", crs = terra::crs(r))
  c(list(cs_tiles = cs_tiles, tile_num = ids), layout)
}

# Convert a map distance to a whole number of cells, rounding up. A distance
# that is an exact multiple of the cell size can divide to a value just above
# the whole number in floating point (20 * 463.312716528 / 463.312716528 is
# 20.000000000000004), and plain ceiling() would then add a cell. The
# tolerance absorbs that rounding error but is far smaller than any real
# fraction of a cell, so genuine partial cells still round up.
cells_from_distance <- function(distance, res, tol = sqrt(.Machine$double.eps)) {
  ceiling(distance / res - tol)
}

# Planning needs only alignment and dimensions, even for millions of tiles.
tile_dimensions <- function(resx, tile_d, tile_trim, landmark) {
  npix <- as.integer(landmark)
  tile_cells_raw <- cells_from_distance(tile_d, resx)
  tile_cells <- max(npix, ceiling(tile_cells_raw / npix) * npix)

  # npix = landmark (number of pixels in coarse-grain window)
  # tile_trim = user's requested *minimum* overlap in map units

  min_cells <- max(
    floor(npix / 2),          # need at least half-window on each side
    cells_from_distance(tile_trim, resx) # user minimum in cells
  )

  # force overlap_cells to be a multiple of npix
  overlap_cells <- ceiling(min_cells / npix) * npix
  overlap_dist  <- overlap_cells * resx      # effective tile_trim in map units


  list(
    overlap_cells = overlap_cells,
    tile_cells    = tile_cells,
    tile_width    = tile_cells * resx,
    tile_trim     = overlap_dist,
    landmark      = npix
  )
}
