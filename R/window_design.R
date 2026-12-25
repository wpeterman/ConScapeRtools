#' Convert a tile design between map units and cells
#'
#' @description
#' `window_design()` expresses one tile geometry in two forms: `tile_d` and
#' `tile_trim` in map units, and `centersize` and `buffer` in cells. It also
#' reports how much larger each buffered tile is than its center, which is
#' the main driver of computing cost. Use it after [tile_design()] to get
#' arguments for [conscape_prep()], or on its own to see how a given center
#' and buffer would divide a raster.
#'
#' @param r `SpatRaster` that sets the cell size and raster dimensions. Use the
#'   analysis raster or another raster on the same grid.
#' @param design Optional object returned by [tile_design()]. When supplied,
#'   `tile_d`, `tile_trim`, and `landmark` are read from it unless you also
#'   pass those arguments. Its `theta` and `distance_scale` are copied into the
#'   result unchanged.
#' @param tile_d Tile center width in map units. Not needed when `design`, or
#'   `centersize` and `buffer`, are supplied.
#' @param tile_trim Buffer width in map units. Not needed when `design`, or
#'   `centersize` and `buffer`, are supplied.
#' @param landmark Positive integer giving the coarse-graining window width in
#'   cells. Map-unit widths are rounded up to multiples of this value, as in
#'   [conscape_prep()]. Default `NULL` uses `design$landmark` when available
#'   and `10L` otherwise.
#' @param centersize,buffer Optional center and buffer widths given directly,
#'   in cells unless `window_units = "map"`. Supply both or neither. They are
#'   rounded up to whole cells but not to multiples of `landmark`;
#'   [conscape_prep()] rounds them further. Check
#'   `diagnostics$landmark_aligned` before passing them on.
#' @param window_units Units for `centersize` and `buffer`: `"cells"`
#'   (default) or `"map"` (map units).
#'
#' @details
#' # Centers and buffers
#'
#' * `centersize` is the width of a tile center. Under the default
#'   `target_mode = "center"` in [conscape_prep()], only center cells act as
#'   targets, and tile centers do not overlap.
#' * `buffer` is the width of the margin around the center. Source qualities
#'   and affinities in the buffer take part in the calculation, so movement
#'   toward the center is not cut off at the center edge. Buffer outputs from
#'   neighboring tiles are added together when the tiles are reassembled.
#'
#' A buffered tile is `centersize + 2 * buffer` cells wide.
#'
#' # Rounding
#'
#' When you supply `design`, or `tile_d` and `tile_trim`, `window_design()`
#' applies the same landmark rounding as [conscape_prep()], so the result
#' matches the tiles that [conscape_prep()] will build:
#'
#' * `centersize` is the rounded center width in cells;
#' * `buffer` is the rounded buffer width in cells;
#' * `tile_d` equals `centersize` times the cell size; and
#' * `tile_trim` equals `buffer` times the cell size.
#'
#' When you supply `centersize` and `buffer` directly, they are only rounded up
#' to whole cells. If either is not a multiple of `landmark`,
#' `diagnostics$landmark_aligned` is `FALSE` and [conscape_prep()] will build
#' wider tiles than the diagnostics describe.
#'
#' # Workload diagnostics
#'
#' `overlap_area_factor` is the area of a buffered tile divided by the area of
#' its center, `(centersize + 2 * buffer)^2 / centersize^2`. A value of 4
#' means each tile solves a problem four times larger than the area whose
#' targets it covers. `workload_proxy` multiplies the cells in a buffered tile,
#' the cells in its center, and the number of windows. It ranks designs by
#' relative cost. It does not predict run time.
#'
#' `expected_windows`, and therefore `workload_proxy`, count windows in the
#' layout used by the development backend, where the outer buffer lies inside
#' the raster: window starts run from cell 1 to `n - 2 * buffer` in steps of
#' `centersize`. [conscape_prep()] pads the raster edge instead and creates
#' `ceiling(n / centersize)` tiles along each side, so it can create more
#' tiles than `expected_windows` reports. Use [window_design_scenarios()] or
#' [conscape_efficiency_assessment()] for tile counts from the standard
#' workflow.
#'
#' # Practical guidance
#'
#' * Choose `buffer` from biology first, by running [tile_design()] with a
#'   defensible `max_d` and `trim_threshold`.
#' * Choose `centersize` from computing limits second. Larger centers repeat
#'   less buffer work but need more memory per tile. Smaller centers fit in
#'   less memory but repeat more buffer.
#' * Inspect `overlap_area_factor`. Values near 2 to 4 are reasonable starting
#'   points. Much larger values mean the buffer dominates the center, so most
#'   of the computation is repeated.
#' * Pass `prep_args` to [conscape_prep()]. The experimental development
#'   backend is disabled in this release, and `run_args` is kept only for
#'   future upstream repair.
#'
#' @return
#' An object of class `"ConScapeRtools_window_design"`: a named list with
#' these elements.
#'
#' * `centersize`, `buffer`: center and buffer widths in cells.
#' * `tile_d`, `tile_trim`: the same widths in map units. With
#'   `window_units = "map"`, these are the values you supplied; otherwise they
#'   equal `centersize` and `buffer` times the cell size.
#' * `centersize_map`, `buffer_map`: `centersize` and `buffer` times the cell
#'   size.
#' * `landmark`: the coarse-graining window width in cells.
#' * `theta`, `distance_scale`: copied from `design`, or `NA`.
#' * `prep_args`: a list of `centersize`, `buffer`, `window_units = "cells"`,
#'   `target_mode = "center"`, and `landmark`, ready to pass to
#'   [conscape_prep()] with [do.call()].
#' * `classic_prep_args`: the same request as `tile_d`, `tile_trim`, and
#'   `landmark`.
#' * `run_args`: `centersize` and `buffer` for the disabled development
#'   backend.
#' * `diagnostics`: a list with the raster `nrow`, `ncol`, and `resolution`;
#'   the development-layout window starts `starts_x` and `starts_y` and their
#'   count `expected_windows`; `center_cells` (`centersize^2`);
#'   `source_window_cells` (cells in a buffered tile);
#'   `total_window_width_cells` (`centersize + 2 * buffer`);
#'   `overlap_area_factor`; `workload_proxy`; and `landmark_aligned`, which is
#'   `TRUE` when both widths are multiples of `landmark`.
#'
#' **How to read the output.** Printing the object shows the center and
#' buffer in cells and map units, the buffered tile size, the window count,
#' and the area factor. `summary()` returns the same values as a data frame
#' with a short description of each. Look first at `overlap_area_factor`, then
#' confirm that `landmark_aligned` is `TRUE`.
#'
#' @export
#' @examples
#' library(ConScapeRtools)
#' r <- terra::rast(system.file("extdata", "suitability.asc",
#'                             package = "ConScapeRtools"))
#'
#' # 5400 m centers and 2700 m buffers on a 270 m grid.
#' wd <- window_design(
#'   r = r,
#'   tile_d = 5400,
#'   tile_trim = 2700,
#'   landmark = 10L
#' )
#' wd
#' summary(wd)
#'
#' # Arguments for conscape_prep().
#' wd$prep_args
#'
#' @seealso [tile_design()] for choosing distances, [conscape_prep()] for
#'   building the tiles, [window_design_scenarios()] for comparing center
#'   sizes, and `vignette("v02-tile-design", package = "ConScapeRtools")`.
window_design <- function(r,
                          design = NULL,
                          tile_d = NULL,
                          tile_trim = NULL,
                          landmark = NULL,
                          centersize = NULL,
                          buffer = NULL,
                          window_units = c("cells", "map")) {
  window_units <- match.arg(window_units)

  if (!inherits(r, "SpatRaster")) {
    stop("r must be a SpatRaster.", call. = FALSE)
  }

  if (!is.null(design)) {
    if (is.null(tile_d) && !is.null(design$tile_d)) tile_d <- design$tile_d
    if (is.null(tile_trim) && !is.null(design$tile_trim)) tile_trim <- design$tile_trim
    if (is.null(landmark) && !is.null(design$landmark)) landmark <- design$landmark
  }
  if (is.null(landmark)) landmark <- 10L
  if (!is.numeric(landmark) || length(landmark) != 1L ||
      is.na(landmark) || !is.finite(landmark) || landmark < 1 ||
      landmark > .Machine$integer.max || landmark != floor(landmark)) {
    stop("landmark must be a positive integer.", call. = FALSE)
  }
  landmark <- as.integer(landmark)

  resx <- terra::res(r)[1]
  resy <- terra::res(r)[2]
  if (!isTRUE(all.equal(resx, resy))) {
    warning("Non-square cells; using x-resolution for window design.")
  }

  using_window_args <- !is.null(centersize) || !is.null(buffer)
  if (using_window_args) {
    if (is.null(centersize) || is.null(buffer)) {
      stop("Supply both centersize and buffer, or supply neither.", call. = FALSE)
    }
    validate_positive_scalar(centersize, "centersize")
    validate_nonnegative_scalar(buffer, "buffer")

    if (identical(window_units, "cells")) {
      centersize_cells <- as.integer(ceiling(centersize))
      buffer_cells <- as.integer(ceiling(buffer))
      tile_d <- centersize_cells * resx
      tile_trim <- buffer_cells * resx
    } else {
      tile_d <- centersize
      tile_trim <- buffer
      centersize_cells <- as.integer(cells_from_distance(tile_d, resx))
      buffer_cells <- as.integer(cells_from_distance(tile_trim, resx))
    }
  } else {
    if (is.null(tile_d) || is.null(tile_trim)) {
      stop(
        "Supply design, tile_d and tile_trim, or centersize and buffer.",
        call. = FALSE
      )
    }
    validate_positive_scalar(tile_d, "tile_d")
    validate_nonnegative_scalar(tile_trim, "tile_trim")
    layout <- tile_dimensions(resx, tile_d, tile_trim, landmark)
    centersize_cells <- as.integer(layout$tile_cells)
    buffer_cells <- as.integer(layout$overlap_cells)
    tile_d <- as.numeric(layout$tile_width)
    tile_trim <- as.numeric(layout$tile_trim)
  }

  if (centersize_cells < 1L) {
    stop("centersize must resolve to at least one raster cell.", call. = FALSE)
  }
  if (buffer_cells < 0L) {
    stop("buffer must resolve to a non-negative number of cells.", call. = FALSE)
  }

  ncols <- terra::ncol(r)
  nrows <- terra::nrow(r)
  starts_x <- window_starts(ncols, centersize_cells, buffer_cells)
  starts_y <- window_starts(nrows, centersize_cells, buffer_cells)
  # A virtual raster can have more windows than fit in a signed integer.
  expected_windows <- as.double(length(starts_x)) * length(starts_y)
  if (expected_windows <= .Machine$integer.max) expected_windows <- as.integer(expected_windows)
  window_width <- centersize_cells + 2 * buffer_cells
  if (window_width <= .Machine$integer.max) window_width <- as.integer(window_width)
  source_window_cells <- window_width^2
  center_cells <- centersize_cells^2
  overlap_area_factor <- source_window_cells / center_cells
  workload_proxy <- expected_windows * source_window_cells * center_cells

  diagnostics <- list(
    nrow = nrows,
    ncol = ncols,
    resolution = c(x = resx, y = resy),
    starts_x = starts_x,
    starts_y = starts_y,
    expected_windows = expected_windows,
    center_cells = center_cells,
    source_window_cells = source_window_cells,
    total_window_width_cells = window_width,
    overlap_area_factor = overlap_area_factor,
    workload_proxy = workload_proxy,
    landmark_aligned = all(c(centersize_cells, buffer_cells) %% landmark == 0L)
  )

  out <- list(
    centersize = centersize_cells,
    buffer = buffer_cells,
    tile_d = as.numeric(tile_d),
    tile_trim = as.numeric(tile_trim),
    centersize_map = centersize_cells * resx,
    buffer_map = buffer_cells * resx,
    landmark = landmark,
    theta = if (!is.null(design) && !is.null(design$theta)) design$theta else NA_real_,
    distance_scale = if (!is.null(design) && !is.null(design$distance_scale)) {
      design$distance_scale
    } else {
      NA_real_
    },
    run_args = list(
      centersize = centersize_cells,
      buffer = buffer_cells
    ),
    prep_args = list(
      centersize = centersize_cells,
      buffer = buffer_cells,
      window_units = "cells",
      target_mode = "center",
      landmark = landmark
    ),
    classic_prep_args = list(
      tile_d = as.numeric(tile_d),
      tile_trim = as.numeric(tile_trim),
      landmark = landmark
    ),
    diagnostics = diagnostics
  )
  class(out) <- "ConScapeRtools_window_design"
  out
}

validate_positive_scalar <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || !is.finite(x) || x <= 0) {
    stop(name, " must be a single positive numeric value.", call. = FALSE)
  }
}

validate_nonnegative_scalar <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || !is.finite(x) || x < 0) {
    stop(name, " must be a single non-negative numeric value.", call. = FALSE)
  }
}

window_starts <- function(n, centersize, buffer) {
  limit <- n - 2 * buffer
  if (limit < 1L) {
    return(integer())
  }
  as.integer(seq.int(1L, limit, by = centersize))
}
