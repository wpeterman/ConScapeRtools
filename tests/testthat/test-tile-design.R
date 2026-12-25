test_that("exp_distance validates probabilities and rates", {
  exp_distance <- getFromNamespace("exp_distance", "ConScapeRtools")

  expect_equal(exp_distance(0.5, lambda = 2), -log(0.5) / 2)
  expect_error(exp_distance(0, lambda = 2), "between 0 and 1")
  expect_error(exp_distance(1, lambda = 2), "between 0 and 1")
  expect_error(exp_distance(0.5, lambda = 0), "positive")
})

test_that("exp_opt penalizes decay values below the threshold", {
  exp_opt <- getFromNamespace("exp_opt", "ConScapeRtools")
  dists <- matrix(c(1, 10, 100), ncol = 1)

  expect_equal(exp_opt(1, dists = dists, cell = 3, threshold = 0.9), -9999)
  expect_gt(exp_opt(1, dists = dists, cell = 1, threshold = 0.001), -1)
})

test_that("expected_cost_from_source handles compact source outputs", {
  extract <- getFromNamespace("expected_cost_from_source", "ConScapeRtools")

  expect_equal(extract(1:4, source_cell = 2), matrix(1:4, ncol = 1))
  expect_equal(extract(matrix(1:4, ncol = 1), source_cell = 2), matrix(1:4, ncol = 1))
  expect_equal(extract(matrix(1:4, nrow = 1), source_cell = 2), matrix(1:4, ncol = 1))

  full <- matrix(seq_len(12), nrow = 4, ncol = 3)
  expect_equal(extract(full, source_cell = 2), matrix(full[, 2], ncol = 1))
})

test_that("tile trim is derived from map distance and proximity", {
  trim_distance <- getFromNamespace("trim_distance_from_proximity", "ConScapeRtools")
  prox_at_distance <- getFromNamespace("proximity_at_map_distance", "ConScapeRtools")

  map_distance <- c(0, 10, 20, 30, 40)
  proximity <- c(1, 0.2, 0.04, 0.008, 0.001)

  expect_equal(trim_distance(map_distance, proximity, threshold = 0.01), 30)
  expect_error(trim_distance(map_distance, rep(1, 5), threshold = 0.01),
               "does not reach")
  expect_equal(trim_distance(map_distance, c(1, 0.001, 0.04, 0.008, 0.001),
                             threshold = 0.01), 30)
  expect_equal(prox_at_distance(map_distance, proximity, distance = 20), 0.04)
  expect_equal(prox_at_distance(map_distance, proximity, distance = 30), 0.008)
})

test_that("tile_design uses target as source when source is omitted", {
  r <- make_test_raster(n = 5, vals = 1)

  testthat::local_mocked_bindings(
    juliaSetupOk = function() TRUE,
    ConScapeR_setup = function(...) invisible(TRUE),
    Grid = function(...) "grid",
    GridRSP = function(...) "rsp",
    expected_cost = function(...) matrix(sqrt(outer((-3:3)^2, (-3:3)^2, "+")), ncol = 1),
    juliaEval = function(...) TRUE,
    stopJulia = function() invisible(TRUE),
    .package = "ConScapeRtools"
  )

  expect_message(
    out <- tile_design(
      r_mov = r,
      r_target = r,
      max_d = 2,
      theta = 0.2,
      jl_home = "C:/Julia/bin"
    ),
    "r_source not provided"
  )

  expect_s3_class(out, "ConScapeRtools_design")
  expect_true(all(c(
    "distance_scale", "exp_d", "tile_d", "tile_trim", "theta",
    "centersize", "buffer", "landmark", "trim_threshold",
    "overlap_area_factor", "window", "diagnostics"
  ) %in% names(out)))
  expect_equal(out$distance_scale, out$exp_d)
  expect_equal(out$centersize, out$diagnostics$tile_cells)
  expect_equal(out$buffer, out$diagnostics$overlap_cells)
  expect_s3_class(out$window, "ConScapeRtools_window_design")
  expect_equal(out$window$centersize, out$centersize)
  expect_equal(out$window$buffer, out$buffer)
  expect_equal(out$theta, 0.2)
  expect_equal(out$trim_threshold, 0.01)
  expect_gt(out$tile_d, 0)
  expect_gt(out$tile_trim, 0)
  expect_true(all(c(
    "requested_tile_trim", "effective_tile_trim", "expected_tile_count",
    "overlap_area_factor", "proximity_at_effective_trim"
  ) %in% names(out$diagnostics)))
})

test_that("tile_design uses source as target when target is omitted", {
  r <- make_test_raster(n = 5, vals = 1)

  testthat::local_mocked_bindings(
    juliaSetupOk = function() TRUE,
    ConScapeR_setup = function(...) invisible(TRUE),
    Grid = function(...) "grid",
    GridRSP = function(...) "rsp",
    expected_cost = function(...) matrix(sqrt(outer((-3:3)^2, (-3:3)^2, "+")), ncol = 1),
    juliaEval = function(...) TRUE,
    stopJulia = function() invisible(TRUE),
    .package = "ConScapeRtools"
  )

  expect_message(
    out <- tile_design(
      r_mov = r,
      r_source = r,
      max_d = 2,
      theta = 0.3,
      jl_home = "C:/Julia/bin"
    ),
    "r_target not provided"
  )
  expect_equal(out$theta, 0.3)
})

test_that("tile_design rejects invalid Julia setup", {
  r <- make_test_raster(n = 5, vals = 1)

  testthat::local_mocked_bindings(
    juliaSetupOk = function() FALSE,
    .package = "ConScapeRtools"
  )

  expect_error(
    tile_design(
      r_mov = r,
      r_source = r,
      max_d = 2,
      jl_home = "bad-bin"
    ),
    "path to the Julia"
  )
})

test_that("tile_design calibration raster is compact and center-referenced", {
  r <- make_test_raster(n = 5, vals = 1)
  captured <- NULL

  testthat::local_mocked_bindings(
    juliaSetupOk = function() TRUE,
    ConScapeR_setup = function(...) invisible(TRUE),
    Grid = function(affinities, sources, targets, costs) {
      captured <<- list(affinities = affinities, sources = sources, targets = targets)
      "grid"
    },
    GridRSP = function(...) "rsp",
    expected_cost = function(...) {
      xy <- terra::crds(captured$affinities)
      center <- xy[terra::cellFromRowCol(
        captured$affinities,
        row = ceiling(terra::nrow(captured$affinities) / 2),
        col = ceiling(terra::ncol(captured$affinities) / 2)
      ), ]
      matrix(sqrt((xy[, 1] - center[1])^2 + (xy[, 2] - center[2])^2), ncol = 1)
    },
    juliaEval = function(...) TRUE,
    stopJulia = function() invisible(TRUE),
    .package = "ConScapeRtools"
  )

  out <- tile_design(
    r_mov = r,
    r_target = r,
    max_d = 2,
    theta = 0.2,
    jl_home = "C:/Julia/bin",
    trim_threshold = 0.02,
    overlap_area_factor = 1.5,
    landmark = 5L
  )

  expect_false(any(is.nan(terra::values(captured$affinities, mat = FALSE))))
  expect_equal(unique(terra::values(captured$affinities, mat = FALSE)), 1)
  expect_equal(sum(terra::values(captured$sources, mat = FALSE) > 0), 1)
  expect_equal(
    terra::values(captured$sources, mat = FALSE)[out$diagnostics$source_cell],
    1
  )
  expect_equal(sum(terra::values(captured$targets, mat = FALSE) > 0), 1)
  expect_equal(
    terra::values(captured$targets, mat = FALSE)[out$diagnostics$source_cell],
    1
  )
  expect_gte(out$diagnostics$calibration_radius, 2)
  expect_lte(out$diagnostics$calibration_cells, 49)
  expect_gt(out$diagnostics$source_cell, 1)
  expect_equal(out$diagnostics$source_cell_count, 1L)
  expect_equal(out$diagnostics$target_cell_count, 1L)
  expect_lte(out$diagnostics$proximity_at_effective_trim, 0.02)
  expect_equal(out$diagnostics$tile_width_source, "overlap_area_factor")
  expect_equal(out$landmark, 5L)
})

test_that("tile_design supports explicit tile width and max tile cells", {
  r <- make_test_raster(n = 20, vals = 1)

  testthat::local_mocked_bindings(
    juliaSetupOk = function() TRUE,
    ConScapeR_setup = function(...) invisible(TRUE),
    Grid = function(...) "grid",
    GridRSP = function(...) "rsp",
    expected_cost = function(...) matrix(sqrt(outer((-3:3)^2, (-3:3)^2, "+")), ncol = 1),
    juliaEval = function(...) TRUE,
    stopJulia = function() invisible(TRUE),
    .package = "ConScapeRtools"
  )

  by_width <- tile_design(
    r_mov = r,
    r_target = r,
    max_d = 2,
    jl_home = "C:/Julia/bin",
    tile_width = 8,
    landmark = 2L
  )
  expect_equal(by_width$diagnostics$tile_width_source, "tile_width")
  expect_gte(by_width$tile_d, 8)

  by_cells <- tile_design(
    r_mov = r,
    r_target = r,
    max_d = 2,
    jl_home = "C:/Julia/bin",
    max_tile_cells = 16,
    landmark = 2L
  )
  expect_equal(by_cells$diagnostics$tile_width_source, "max_tile_cells")
  expect_gte(by_cells$tile_d, 4)

  expect_error(
    tile_design(
      r_mov = r,
      r_target = r,
      max_d = 2,
      jl_home = "C:/Julia/bin",
      tile_width = 8,
      max_tile_cells = 16
    ),
    "either tile_width or max_tile_cells"
  )
})

test_that("tile_design can keep Julia open when requested", {
  r <- make_test_raster(n = 5, vals = 1)
  stop_calls <- 0L
  eval_calls <- 0L

  testthat::local_mocked_bindings(
    juliaSetupOk = function() TRUE,
    ConScapeR_setup = function(...) invisible(TRUE),
    Grid = function(...) "grid",
    GridRSP = function(...) "rsp",
    expected_cost = function(...) matrix(sqrt(outer((-3:3)^2, (-3:3)^2, "+")), ncol = 1),
    juliaEval = function(...) {
      eval_calls <<- eval_calls + 1L
      TRUE
    },
    stopJulia = function() {
      stop_calls <<- stop_calls + 1L
      invisible(TRUE)
    },
    .package = "ConScapeRtools"
  )

  out <- tile_design(
    r_mov = r,
    r_target = r,
    max_d = 2,
    jl_home = "C:/Julia/bin",
    stop_julia = FALSE
  )

  expect_s3_class(out, "ConScapeRtools_design")
  expect_equal(stop_calls, 0L)
  expect_equal(eval_calls, 0L)
})
test_that("calibration rejects angular coordinates before starting Julia", {
  r <- make_test_raster(n = 3, vals = 0.5, crs = "EPSG:4326")
  expect_error(tile_design(r_mov = r, r_target = r, max_d = 1000, jl_home = "unused"),
               "projected linear units")
})

test_that("tile_design keeps exact tile widths at awkward resolutions", {
  res <- 463.312716528
  r <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20 * res,
                   ymin = 0, ymax = 20 * res, vals = 1)

  testthat::local_mocked_bindings(
    juliaSetupOk = function() TRUE,
    ConScapeR_setup = function(...) invisible(TRUE),
    Grid = function(...) "grid",
    GridRSP = function(...) "rsp",
    expected_cost = function(...) matrix(sqrt(outer((-3:3)^2, (-3:3)^2, "+")), ncol = 1),
    juliaEval = function(...) TRUE,
    stopJulia = function() invisible(TRUE),
    .package = "ConScapeRtools"
  )

  # sqrt(400) * res is an exact multiple of the cell size.
  out <- tile_design(
    r_mov = r,
    r_target = r,
    max_d = 2 * res,
    jl_home = "C:/Julia/bin",
    max_tile_cells = 400,
    landmark = 2L
  )
  expect_equal(out$diagnostics$calibration_ncol, 7)
  expect_equal(out$diagnostics$tile_cells, 20)
  expect_equal(out$centersize, 20L)
  expect_equal(out$tile_d, 20 * res)
})
