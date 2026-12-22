test_that("planning counts padded tiles without constructing polygons", {
  r <- terra::rast(nrows = 7, ncols = 11, xmin = -12, xmax = 10,
                   ymin = 8, ymax = 22, crs = "EPSG:3857")
  tiles <- ConScapeRtools:::make_tiles(r, 7, 6, 2L)
  expect_identical(tiles$tile_num, 1:6)
  expect_equal(as.vector(terra::ext(tiles$cs_tiles[2])), c(-12, -4, 8, 14),
               ignore_attr = TRUE)
  expect_equal(as.vector(terra::ext(tiles$cs_tiles[6])), c(4, 10, 8, 14),
               ignore_attr = TRUE)
  testthat::local_mocked_bindings(
    make_tiles = function(...) stop("planning should not construct polygons"),
    .package = "ConScapeRtools"
  )
  wd <- window_design(r, tile_d = 7, tile_trim = 6, landmark = 2L)
  expect_equal(wd$diagnostics$expected_windows, 0)
  for (design in list(wd, list(window = wd, centersize = 4L, buffer = 4L, landmark = 2L))) {
    scenario <- window_design_scenarios(design = design, centersize = c(4, 2))
    expect_equal(scenario$expected_windows, c(6, 24))
    expect_equal(scenario$expected_windows,
                 window_design_scenarios(r, design, centersize = c(4, 2))$expected_windows)
  }
})

test_that("tile diagnostics count finite values and skipped centers", {
  r <- make_test_raster(n = 4, vals = 0.5, crs = "EPSG:3857")
  target <- r
  terra::values(target) <- c(NA, 0, 1, 2, 0, NA, 3, NA, rep(1, 8))
  prep <- conscape_prep(centersize = 2, buffer = 0, landmark = 1L, progress = FALSE,
                        r_target = target, r_src = r, r_mov = r)
  d <- prep$tile_diagnostics
  expect_equal(d$n_finite_target, c(2, 4, 3, 4))
  expect_equal(d$n_positive_target, c(0, 4, 3, 4))
  expect_type(d$n_positive_move, "double")
  expect_equal(prep$tile_num, 2:4)
  s <- summary(prep)
  expect_identical(s$value[s$field == "bad_tiles_removed"], "1")
})

test_that("window arithmetic handles very large virtual rasters", {
  r <- terra::rast(nrows = 50000, ncols = 50000, xmin = 0, xmax = 50000,
                   ymin = 0, ymax = 50000, crs = "EPSG:3857")
  wd <- window_design(r, centersize = 1, buffer = 0, landmark = 1L)
  expect_equal(wd$diagnostics$expected_windows, 2.5e9)
  expect_equal(wd$diagnostics$workload_proxy, 2.5e9)
  expect_error(window_design_scenarios(r, centersize = .Machine$integer.max, buffer = 0,
                                       landmark = 2L), "too large")
  expect_error(window_design_scenarios(r, centersize = 2, buffer = .Machine$integer.max,
                                       landmark = 2L), "too large")
})

test_that("prep clears only the specified directory when its name contains brackets", {
  root <- tempfile()
  out <- file.path(root, "tiles[1]")
  other <- file.path(root, "tiles1")
  for (path in c(out, other)) {
    dir.create(file.path(path, "target"), recursive = TRUE)
    writeLines("existing", file.path(path, "target", "existing.txt"))
  }
  r <- make_test_raster(n = 3)
  conscape_prep(centersize = 3, buffer = 0, landmark = 1L, progress = FALSE,
                r_target = r, r_src = r, r_mov = r, asc_dir = out, clear_dir = TRUE)
  expect_true(file.exists(file.path(other, "target", "existing.txt")))
  expect_false(file.exists(file.path(out, "target", "existing.txt")))
  expect_true(file.exists(file.path(out, "target", "r_1.asc")))
})

test_that("removing a whole triplet cannot silently drop a center", {
  r <- make_test_raster(n = 4)
  prep <- conscape_prep(centersize = 2, buffer = 0, landmark = 1L, progress = FALSE,
                        r_target = r, r_src = r, r_mov = r)
  unlink(file.path(c(prep$target, prep$src, prep$mov), "r_2.asc"))
  out <- tempfile()
  dir.create(out)
  marker <- file.path(out, "keep")
  writeLines("keep", marker)
  expect_error(run_conscape(conscape_prep = prep, out_dir = out, jl_home = "unused"),
               "written tiles")
  expect_true(file.exists(marker))
})

test_that("unsupported sensitivity combinations fail before clearing outputs", {
  check <- ConScapeRtools:::validate_sensitivity_model
  spec <- conscape_sensitivity
  r <- make_test_raster(n = 3)
  out <- tempfile()
  dir.create(out)
  marker <- file.path(out, "keep")
  writeLines("keep", marker)
  for (conn in c("free_energy", "least_cost", "power_mean", "survival")) {
    expect_error(run_conscape(out_dir = out, target_qualities = r, source_qualities = r,
        affinities = r, sensitivity = TRUE, connectivity_function = conn,
        landmark = 1L, jl_home = "unused"), "simulation")
    expect_true(file.exists(marker))
  }
  reverse <- spec("C&A=f(C)")
  expect_error(check(reverse, "expected_cost", "inverse", 0.1), "simulation")
  expect_error(check(reverse, "expected_cost", "odds_for", 0.1), "odds")
  expect_error(check(spec(method = "simulation"), "expected_cost", "x -> x", 0.1), "named")
  expect_error(check(spec("Q", diagvalue = 0), "expected_cost", "minuslog", 0.1), "diagvalue")
  expect_error(check(spec("C", "eigenanalysis", diagvalue = 0), "expected_cost",
                     "minuslog", 0.1), "diagvalue")
  expect_error(check(spec(target_equal_source = FALSE), "expected_cost", "minuslog", 0.1),
               "target_equal_source")
  expect_silent(check(spec("Q"), "free_energy_distance", "minuslog", 0.1))
  expect_silent(check(spec(), "expected_cost", "inverse", 0.1))
  expect_silent(check(spec(), "power_mean_proximity", "minuslog", 1))
  expect_silent(check(spec("C&A=f(C)", method = "simulation"), "least_cost_distance",
                      "inverse", 0.1))
})

test_that("a failed batch job overrides a complete output file count", {
  mock_julia()
  r <- make_test_raster(n = 3)
  prep <- conscape_prep(centersize = 3, buffer = 0, landmark = 1L, progress = FALSE,
                        r_target = r, r_src = r, r_mov = r)
  testthat::local_mocked_bindings(
    juliaCall = function(name, src_dir, mov_dir, target_dir, out_dir, ...) {
      write_fake_conscape_outputs(out_dir, file.path(target_dir, "r_1.asc"), "-r_1")
      writeLines(c("index,tile,status", "1,r_1.asc,failed"),
                 file.path(out_dir, "conscape_batch_diagnostics.csv"))
      "failed"
    }, .package = "ConScapeRtools"
  )
  run <- function(mosaic) run_conscape(conscape_prep = prep, out_dir = tempfile(),
      jl_home = "mock", parallel = TRUE, progress = FALSE, mosaic = mosaic)
  expect_error(run(TRUE), "failed tiles")
  expect_warning(out <- run(FALSE), "failed tiles")
  expect_identical(out$diagnostics$batch$status, "failed")
})

test_that("Julia load errors identify the missing artifact and preserve outputs", {
  mock_julia()
  testthat::local_mocked_bindings(
    juliaEval = function(expr) if (grepl("isdefined", expr)) FALSE else "artifact unavailable",
    .package = "ConScapeRtools"
  )
  expect_error(ConScapeRtools:::check_julia_pkgs("ConScape"), "artifact unavailable")
  r <- make_test_raster(n = 3)
  out <- tempfile()
  dir.create(out)
  marker <- file.path(out, "keep")
  writeLines("keep", marker)
  expect_error(run_conscape(out_dir = out, target_qualities = r, source_qualities = r,
      affinities = r, sensitivity = TRUE, landmark = 1L, jl_home = "mock"),
      "ConScape.sensitivity is unavailable")
  expect_true(file.exists(marker))
})
