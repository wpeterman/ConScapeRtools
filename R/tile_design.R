#' Design tiling and decay parameters for ConScape
#'
#' @description
#' `tile_design()` turns a biological question, "how far can this species
#' move through ideal habitat?", into the numbers a tiled ConScape analysis
#' needs:
#'
#' * `distance_scale`, which sets how fast proximity decays with movement
#'   cost, for [run_conscape()];
#' * `tile_trim`, a buffer wide enough that cells beyond it contribute little,
#'   for [conscape_prep()]; and
#' * `tile_d`, a tile center width that balances buffer overhead against
#'   tile size, for [conscape_prep()].
#'
#' It builds a small synthetic landscape of uniform ideal habitat, runs
#' ConScape's randomized shortest-path model from its center cell, and
#' chooses `distance_scale` so that proximity at `max_d` equals
#' `calibration_threshold`.
#'
#' @param r_mov Single-layer `SpatRaster` of affinities (higher values mean
#'   easier movement) with square cells. Use a projected coordinate reference
#'   system whose linear units match `max_d`. Only the cell size and the
#'   maximum value are used.
#' @param r_source,r_target Single-layer `SpatRaster` objects of source and
#'   target quality. Supply at least one; when only one is supplied, it is
#'   used for both. Only their maximum values are used, to give the center
#'   cell of the calibration landscape positive quality.
#' @param max_d Maximum movement distance through ideal habitat, in the map
#'   units of `r_mov` (usually meters). This is the distance at which
#'   proximity falls to `calibration_threshold`. Take it from dispersal data
#'   or the literature for the species.
#' @param theta Positive number controlling how random the movement paths
#'   are. Values near 0 give nearly random walks; large values approach
#'   least-cost paths. Default `0.1`. Pass the same value to [run_conscape()],
#'   because `distance_scale` is calibrated for this `theta`.
#' @param jl_home Path to the `bin` folder that holds the Julia executable.
#'   Run `Sys.BINDIR` in Julia to print it.
#' @param calibration_threshold Proximity at `max_d`, between 0 and 1. Default
#'   `0.025` means that a cell `max_d` away through ideal habitat carries
#'   0.025 times the weight of a cell reached at zero cost. Smaller values make
#'   proximity decay faster.
#' @param trim_threshold Proximity at the buffer edge, between 0 and 1.
#'   `tile_trim` is set to the smallest sampled distance beyond which every
#'   cell's proximity is at or below this value. Smaller values give wider
#'   buffers. Default `0.01`. This bounds proximity on the calibration
#'   landscape only, not the error on a real landscape.
#' @param tile_width Optional tile center width in map units. Use it when
#'   memory or run time requires a specific tile size. Default `NULL` lets
#'   `max_tile_cells` or `overlap_area_factor` set the width.
#' @param max_tile_cells Optional number of center cells per tile, used when
#'   `tile_width` is `NULL`. The center is made `ceiling(sqrt(max_tile_cells))`
#'   cells wide and then rounded up to a multiple of `landmark`, so the actual
#'   number of center cells is at least this value. Supply `tile_width` or
#'   `max_tile_cells`, not both.
#' @param overlap_area_factor Desired ratio of buffered tile area to center
#'   area, used when `tile_width` and `max_tile_cells` are both `NULL`. Must be
#'   greater than 1. Default `2`, which picks the center width at which a
#'   buffered tile covers about twice the area of its center. Rounding the
#'   width up makes the realized factor slightly smaller.
#' @param landmark Positive integer giving the coarse-graining window width in
#'   cells. `tile_d` and `tile_trim` are rounded up to multiples of it, exactly
#'   as in [conscape_prep()]. Default `10L`. Pass the same value to
#'   [conscape_prep()].
#' @param stop_julia Logical. If `TRUE` (default), close Julia when the
#'   function exits. Set `FALSE` to keep Julia open for repeated calls with the
#'   same settings, and call [conscape_julia_stop()] when finished.
#'
#' @details
#' # How the calibration works
#'
#' The calibration landscape is a square of cells, all set to the maximum
#' affinity in `r_mov`, large enough that the center cell can reach `max_d`
#' and the distance where proximity falls to `trim_threshold`. Only the
#' center cell has source and target quality, which keeps the calculation
#' small. ConScape computes the expected cost of moving from the center to
#' every other cell, and `distance_scale` is solved exactly as
#' `-cost / log(calibration_threshold)` at the cell closest to `max_d`. The
#' value is not rounded or searched over a fixed interval.
#'
#' `distance_scale` is in expected-cost units, not map units. `tile_trim` is a
#' map distance read from the resulting proximity curve, and calibration
#' fails if no sampled distance meets `trim_threshold`. Because the landscape
#' is uniform ideal habitat, the buffer it suggests is a starting point.
#' Confirm on representative inputs that results stop changing as the buffer
#' grows; see
#' `vignette("v03-validation-performance", package = "ConScapeRtools")`.
#'
#' # Assumptions
#'
#' * The calibration uses `cost_function = "minuslog"` and
#'   `connectivity_function = "expected_cost"`, the defaults of
#'   [run_conscape()]. The calibrated `distance_scale` does not carry over to
#'   other cost functions or distance measures, and
#'   `"survival_probability"` and `"power_mean_proximity"` ignore it.
#' * With `"minuslog"` costs, affinities above 1 give negative costs, so keep
#'   `r_mov` values at or below 1.
#' * Geographic (longitude and latitude) rasters are rejected. A raster with no
#'   coordinate reference system is accepted on the assumption that its
#'   coordinates already use the units of `max_d`.
#'
#' # From calibration to tiles
#'
#' The trim distance is rounded up to whole cells and then to a multiple of
#' `landmark`. The center width comes from `tile_width`, `max_tile_cells`, or
#' `overlap_area_factor`, in that order of priority, and is rounded the same
#' way. Pass `tile_d`, `tile_trim`, and `landmark` to [conscape_prep()], and
#' `distance_scale` and `theta` to [run_conscape()].
#'
#' The function relies on helper routines adapted from the `ConScapeR`
#' package (<https://github.com/ConScape/ConScapeR>) and calls Julia through
#' `JuliaConnectoR`.
#'
#' @return
#' An object of class `"ConScapeRtools_design"`: a named list with these
#' elements. The function also prints a short colored summary to the console.
#'
#' * `distance_scale`: calibrated decay scale in expected-cost units. Pass it
#'   to [run_conscape()].
#' * `exp_d`: the same value under its older name.
#' * `tile_d`: tile center width in map units, after rounding.
#' * `tile_trim`: buffer width in map units, after rounding.
#' * `centersize`, `buffer`: the same widths in cells.
#' * `theta`: the `theta` used for calibration.
#' * `landmark`: the landmark value used for rounding.
#' * `trim_threshold`: the requested proximity at the buffer edge.
#' * `overlap_area_factor`: the realized ratio of buffered tile area to center
#'   area.
#' * `window`: the matching [window_design()] object for `r_mov`.
#' * `diagnostics`: a list with the requested, cell-aligned, and effective
#'   trim (`requested_tile_trim`, `cell_aligned_tile_trim`,
#'   `effective_tile_trim`); the requested and effective center width; the
#'   argument that set the width (`tile_width_source`); `expected_tile_count`
#'   for `r_mov`; `tile_cells` and `overlap_cells`; the proximity at the
#'   requested and effective trim; and the size of the calibration landscape.
#'
#' **How to read the output.** Print the object for the key values. Check
#' `diagnostics$proximity_at_effective_trim`: it should be at or below
#' `trim_threshold`, and it is usually smaller because rounding widens the
#' buffer. A realized `overlap_area_factor` well above the requested value
#' means the buffer is wide relative to the center, so most computation is
#' repeated; a larger `tile_width` lowers it at the cost of more memory per
#' tile. `expected_tile_count` tells you how
#' many tiles [conscape_prep()] will plan before empty tiles are dropped.
#'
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
#'
#' td <- tile_design(r_mov    = affinity,
#'                   r_target = habitat,
#'                   max_d    = 7000,
#'                   theta    = 0.1,
#'                   jl_home  = jl_home,
#'                   trim_threshold = 0.01,
#'                   overlap_area_factor = 2,
#'                   landmark = 5L)
#'
#' td
#' summary(td)
#' td$diagnostics$proximity_at_effective_trim
#'
#' ## Pass results directly to conscape_prep() and run_conscape()
#' # td$tile_d, td$tile_trim, td$landmark  --> conscape_prep()
#' # td$distance_scale, td$theta --> run_conscape()
#' }
#' @seealso [window_design()] and [window_design_scenarios()] for adjusting
#'   the center width, [conscape_prep()] and [run_conscape()] for the next
#'   steps, and `vignette("v02-tile-design", package = "ConScapeRtools")`.
#' @author Bill Peterman
#'
#' @rdname tile_design
#' @importFrom crayon %+% green red bold cyan
#' @importFrom JuliaConnectoR juliaEval juliaImport juliaSetupOk juliaFun stopJulia


tile_design <- function(r_mov,
                        r_source = NULL,
                        r_target = NULL,
                        max_d,
                        theta = 0.1,
                        jl_home,
                        calibration_threshold = 0.025,
                        trim_threshold = 0.01,
                        tile_width = NULL,
                        max_tile_cells = NULL,
                        overlap_area_factor = 2,
                        landmark = 10L,
                        stop_julia = TRUE) {
  if (is.null(r_source) && is.null(r_target)) {
    stop("At least one of r_source or r_target must be provided.")
  }
  if (!is.numeric(max_d) || length(max_d) != 1L || is.na(max_d) || !is.finite(max_d) || max_d <= 0) {
    stop("max_d must be a single positive numeric value.", call. = FALSE)
  }
  if (!is.numeric(theta) || length(theta) != 1L || is.na(theta) || !is.finite(theta) || theta <= 0) {
    stop("theta must be a single positive numeric value.", call. = FALSE)
  }
  if (!is.numeric(calibration_threshold) || length(calibration_threshold) != 1L ||
      is.na(calibration_threshold) || calibration_threshold <= 0 || calibration_threshold >= 1) {
    stop("calibration_threshold must be a single numeric value between 0 and 1.", call. = FALSE)
  }
  if (!is.numeric(trim_threshold) || length(trim_threshold) != 1L ||
      is.na(trim_threshold) || trim_threshold <= 0 || trim_threshold >= 1) {
    stop("trim_threshold must be a single numeric value between 0 and 1.", call. = FALSE)
  }
  if (!is.numeric(overlap_area_factor) || length(overlap_area_factor) != 1L ||
      is.na(overlap_area_factor) || !is.finite(overlap_area_factor) || overlap_area_factor <= 1) {
    stop("overlap_area_factor must be a single numeric value greater than 1.", call. = FALSE)
  }
  if (!is.null(tile_width) &&
      (!is.numeric(tile_width) || length(tile_width) != 1L || is.na(tile_width) || !is.finite(tile_width) || tile_width <= 0)) {
    stop("tile_width must be NULL or a single positive numeric value.", call. = FALSE)
  }
  if (!is.null(max_tile_cells) &&
      (!is.numeric(max_tile_cells) || length(max_tile_cells) != 1L ||
       is.na(max_tile_cells) || !is.finite(max_tile_cells) || max_tile_cells < 1)) {
    stop("max_tile_cells must be NULL or a single numeric value of at least 1.", call. = FALSE)
  }
  if (!is.null(tile_width) && !is.null(max_tile_cells)) {
    stop("Use either tile_width or max_tile_cells, not both.", call. = FALSE)
  }
  if (!is.numeric(landmark) || length(landmark) != 1L || is.na(landmark) ||
      !is.finite(landmark) || landmark < 1 || landmark > .Machine$integer.max ||
      landmark != floor(landmark)) {
    stop("landmark must be a positive integer.", call. = FALSE)
  }
  if (!is.logical(stop_julia) || length(stop_julia) != 1L || is.na(stop_julia)) {
    stop("stop_julia must be TRUE or FALSE.", call. = FALSE)
  }
  landmark <- as.integer(landmark)
  if (isTRUE(stop_julia)) {
    on.exit({
      g <- h <- NULL
      stop_conscape_julia()
    }, add = TRUE)
  }

  if (!is.null(r_source) && is.null(r_target)) {
    r_target <- r_source
    message("r_target not provided. Using r_source as r_target.")
  } else if (is.null(r_source) && !is.null(r_target)) {
    r_source <- r_target
    message("r_source not provided. Using r_target as r_source.")
  }

  r_res <- terra::res(r_mov)
  validate_conscape_rasters(list(r_mov))
  if (nzchar(terra::crs(r_mov)) && isTRUE(terra::is.lonlat(r_mov))) {
    stop("r_mov must use projected linear units, not longitude/latitude. Project the raster before calibration.",
         call. = FALSE)
  }
  for (r in list(r_source, r_target)) {
    if (!inherits(r, "SpatRaster") || terra::nlyr(r) != 1L) {
      stop("Quality inputs must be single-layer SpatRaster objects.", call. = FALSE)
    }
  }
  resx <- r_res[1]
  resy <- r_res[2]
  trim_extent_factor <- max(1, log(trim_threshold) / log(calibration_threshold))
  calibration_radius <- max_d * trim_extent_factor
  cal_ncol <- max(3L, 2L * cells_from_distance(calibration_radius, resx) + 1L)
  cal_nrow <- max(3L, 2L * cells_from_distance(calibration_radius, resy) + 1L)
  r_crs <- terra::crs(r_mov)

  ## Max Values
  mx_p <- terra::global(r_mov, 'max', na.rm = TRUE)[[1]]
  mx_src <- terra::global(r_source, 'max', na.rm = TRUE)[[1]]
  mx_target <- terra::global(r_target, 'max', na.rm = TRUE)[[1]]
  if (!is.finite(mx_p) || !is.finite(mx_src) || !is.finite(mx_target)) {
    stop("r_mov, r_source, and r_target must contain at least one finite value.", call. = FALSE)
  }

  ## Create a fully connected ideal-habitat calibration raster.
  ## Movement is connected everywhere, but source and target are center-only so
  ## ConScape returns one expected-cost column instead of an all-target matrix.
  mov <- terra::rast(nrows = cal_nrow, ncols = cal_ncol,
                     vals = mx_p,
                     resolution = r_res, crs = r_crs,
                     xmin = 0, xmax = resx * cal_ncol,
                     ymin = 0, ymax = resy * cal_nrow)
  src <- terra::rast(nrows = cal_nrow, ncols = cal_ncol,
                     vals = 0,
                     resolution = r_res, crs = r_crs,
                     xmin = 0, xmax = resx * cal_ncol,
                     ymin = 0, ymax = resy * cal_nrow)
  target <- terra::rast(nrows = cal_nrow, ncols = cal_ncol,
                        vals = 0,
                        resolution = r_res, crs = r_crs,
                        xmin = 0, xmax = resx * cal_ncol,
                        ymin = 0, ymax = resy * cal_nrow)

  center_cell <- terra::cellFromRowCol(
    mov,
    row = ceiling(terra::nrow(mov) / 2),
    col = ceiling(terra::ncol(mov) / 2)
  )
  src[center_cell] <- mx_src
  target[center_cell] <- mx_target
  cell_xy <- terra::crds(target)
  center_coord <- cell_xy[center_cell, ]
  e_dist <- sqrt((cell_xy[, 1] - center_coord[1])^2 +
                   (cell_xy[, 2] - center_coord[2])^2)

  max_cell <- which.min(abs(e_dist - max_d))

  # Create ConScape Grid
  conscape_julia_start(jl_home, quiet = TRUE)
  g <- Grid(affinities = mov,
            sources = src,
            targets = target,
            costs = "minuslog")

  # Create a ConScape GridRSP by providing the randomness parameter theta
  h <- GridRSP(g, theta = theta)

  dists <- expected_cost(h)
  dist_from_source <- expected_cost_from_source(dists, source_cell = center_cell)

  # Solve exp(-cost / scale) = threshold exactly, without an arbitrary search
  # interval or rounding a small, valid scale to zero.
  exp_d_val <- calibrate_distance_scale(dist_from_source[max_cell, 1], calibration_threshold)

  ## Trim and tile size
  source_proximity <- exp(-dist_from_source[, 1] / exp_d_val)
  requested_trim <- trim_distance_from_proximity(
    map_distance = e_dist,
    proximity = source_proximity,
    threshold = trim_threshold
  )
  cell_aligned_trim <- cells_from_distance(requested_trim, resx) * resx

  if (!is.null(tile_width)) {
    raw_tile_width <- tile_width
    tile_width_source <- "tile_width"
  } else if (!is.null(max_tile_cells)) {
    raw_tile_width <- sqrt(max_tile_cells) * resx
    tile_width_source <- "max_tile_cells"
  } else {
    raw_tile_width <- 2 * cell_aligned_trim / (sqrt(overlap_area_factor) - 1)
    tile_width_source <- "overlap_area_factor"
  }
  requested_tile_width <- cells_from_distance(raw_tile_width, resx) * resx
  tile_layout <- tile_dimensions(
    resx = resx,
    tile_d = requested_tile_width,
    tile_trim = cell_aligned_trim,
    landmark = landmark
  )

  effective_tile_width <- as.numeric(tile_layout$tile_width)
  effective_tile_trim <- as.numeric(tile_layout$tile_trim)
  realized_overlap_area_factor <- ((effective_tile_width + 2 * effective_tile_trim) /
                                     effective_tile_width)^2
  proximity_at_requested_trim <- proximity_at_map_distance(
    map_distance = e_dist,
    proximity = source_proximity,
    distance = requested_trim
  )
  proximity_at_effective_trim <- proximity_at_map_distance(
    map_distance = e_dist,
    proximity = source_proximity,
    distance = effective_tile_trim
  )
  diagnostics <- list(
    calibration_threshold = calibration_threshold,
    trim_threshold = trim_threshold,
    requested_tile_trim = as.numeric(requested_trim),
    cell_aligned_tile_trim = as.numeric(cell_aligned_trim),
    effective_tile_trim = effective_tile_trim,
    requested_tile_width = as.numeric(requested_tile_width),
    effective_tile_width = effective_tile_width,
    tile_width_source = tile_width_source,
    max_tile_cells = max_tile_cells,
    landmark = landmark,
    expected_tile_count = ceiling(ncol(r_mov) / tile_layout$tile_cells) *
      ceiling(nrow(r_mov) / tile_layout$tile_cells),
    tile_cells = tile_layout$tile_cells,
    overlap_cells = tile_layout$overlap_cells,
    overlap_area_factor = as.numeric(realized_overlap_area_factor),
    proximity_at_requested_trim = proximity_at_requested_trim,
    proximity_at_effective_trim = proximity_at_effective_trim,
    calibration_nrow = cal_nrow,
    calibration_ncol = cal_ncol,
    calibration_cells = cal_nrow * cal_ncol,
    calibration_radius = calibration_radius,
    trim_extent_factor = trim_extent_factor,
    source_cell = center_cell,
    source_cell_count = 1L,
    target_cell_count = 1L,
    max_d_cell = max_cell,
    max_d_cell_distance = as.numeric(e_dist[max_cell])
  )
  wd <- window_design(
    r = r_mov,
    tile_d = effective_tile_width,
    tile_trim = effective_tile_trim,
    landmark = landmark
  )
  out <- list(distance_scale = exp_d_val,
              exp_d = exp_d_val,
              tile_d = effective_tile_width,
              tile_trim = effective_tile_trim,
              centersize = wd$centersize,
              buffer = wd$buffer,
              theta = as.numeric(theta),
              landmark = landmark,
              trim_threshold = trim_threshold,
              overlap_area_factor = as.numeric(realized_overlap_area_factor),
              window = wd,
              diagnostics = diagnostics)

  cat(green("\n" %+% cyan("     *** Tile Design Parameters ***") %+%"\n",
            "Given a maximum dispersal of " %+% red$bold(max_d) %+%" map units,\n",
            "`distance_scale` should be set to: " %+% red$bold(out$distance_scale) %+% "\n\n",
            "`tile_d` should be at least: " %+% red$bold(out$tile_d) %+%",\n\n",
            "`tile_trim` should be at least: " %+% red$bold(out$tile_trim) %+%",\n\n",
            "Expected tiles: " %+% red$bold(diagnostics$expected_tile_count) %+% "\n",
            "Overlap area factor: " %+% red$bold(round(out$overlap_area_factor, 2)) %+% "\n",
            "Proximity at trim: " %+% red$bold(signif(diagnostics$proximity_at_effective_trim, 3)) %+% "\n\n"))
  class(out) <- 'ConScapeRtools_design'
  return(out)
}

# Optimization function ------------------------------------------------

calibrate_distance_scale <- function(cost, threshold) {
  if (length(cost) != 1L || !is.finite(cost) || cost <= 0) {
    stop("Calibration requires a finite positive expected cost at max_d. Check affinities, resolution, and max_d.", call. = FALSE)
  }
  -cost / log(threshold)
}

exp_opt <- function(x, dists, cell, threshold){
  prox <- exp(-dists[,1] * (1/x))
  y <- threshold - prox[cell]
  if(y > 0){
    y <- -9999
  }
  return(y)
}

expected_cost_from_source <- function(dists, source_cell) {
  if (is.null(dists)) {
    stop("ConScape returned no expected-cost values.", call. = FALSE)
  }
  if (is.null(dim(dists))) {
    return(matrix(as.numeric(dists), ncol = 1))
  }
  if (!is.matrix(dists)) {
    dists <- as.matrix(dists)
  }
  if (ncol(dists) == 1L) {
    return(matrix(dists[, 1], ncol = 1))
  }
  if (nrow(dists) == 1L) {
    return(matrix(dists[1, ], ncol = 1))
  }
  if (ncol(dists) >= source_cell) {
    return(matrix(dists[, source_cell], ncol = 1))
  }
  matrix(dists[, 1], ncol = 1)
}

trim_distance_from_proximity <- function(map_distance, proximity, threshold) {
  ok <- is.finite(map_distance) & is.finite(proximity)
  if (!any(ok)) {
    stop("Could not derive tile_trim because no finite calibration distances were available.",
         call. = FALSE)
  }

  above <- ok & proximity > threshold
  if (!any(above)) {
    positive_distance <- map_distance[ok & map_distance > 0]
    if (!length(positive_distance)) return(0)
    return(min(positive_distance))
  }

  beyond <- ok & map_distance > max(map_distance[above])
  if (!any(beyond)) {
    stop("Calibration grid does not reach the requested trim_threshold. Do not use this grid to infer a sufficient buffer.",
         call. = FALSE)
  }
  min(map_distance[beyond])
}

proximity_at_map_distance <- function(map_distance, proximity, distance) {
  ok <- is.finite(map_distance) & is.finite(proximity)
  beyond <- ok & map_distance >= distance
  if (any(beyond)) {
    return(max(proximity[beyond]))
  }
  farthest <- ok & map_distance == max(map_distance[ok])
  max(proximity[farthest])
}

#' Calculate the distance for a given cumulative density in a negative exponential distribution
#' @noRd

exp_distance <- function(p, lambda) {
  if (p <= 0 || p >= 1) {
    stop("Cumulative density `p` must be between 0 and 1 (exclusive).")
  }
  if (lambda <= 0) {
    stop("Rate parameter `lambda` must be positive.")
  }
  x <- -log(1 - p) / lambda
  return(x)
}

