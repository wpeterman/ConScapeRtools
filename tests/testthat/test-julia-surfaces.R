test_that("registered surfaces share compiled code across calls and preserve masks", {
  skip_on_cran()
  skip_if_not(identical(Sys.getenv("RUN_CONSCAPERTOOLS_INTEGRATION"), "true"))
  jl_home <- Sys.getenv("CONSCAPERTOOLS_JL_HOME")
  skip_if_not(nzchar(jl_home))
  on.exit(conscape_julia_stop(), add = TRUE)
  r <- make_test_raster(n = 4, vals = 0.5, crs = "EPSG:3857")
  quality <- r
  terra::values(quality) <- rep(c(0, 0.4, 0.8, 0.6), 4)
  run <- function(metrics, conn) {
    run_conscape(target_qualities = quality, source_qualities = r, affinities = r,
                 out_dir = tempfile(), jl_home = jl_home, metrics = metrics,
                 connectivity_function = conn, landmark = 1L, progress = FALSE,
                 stop_julia = FALSE)
  }
  all_metrics <- c("fcon", "btwn", "betweenness_qweighted")
  ref <- run(all_metrics, "expected_cost")
  invisible(JuliaConnectoR::juliaEval("global _csrt_method = first(methods(conscape)); nothing"))
  for (conn in c("free_energy_distance", "survival_probability", "power_mean_proximity",
                 "least_cost_distance")) {
    result <- run(all_metrics, conn)
    expect_true(all(is.finite(terra::values(result))))
    expect_equal(terra::values(result[["btwn_qweighted"]]), terra::values(ref[["btwn_qweighted"]]))
  }
  direct <- run("fcon", "least_cost_distance")
  expect_equal(terra::values(direct), terra::values(result[["fcon"]]))
  expect_true(JuliaConnectoR::juliaEval("_csrt_method === first(methods(conscape))"))
})

test_that("analytical quality sensitivity handles true zeros and rejects unequal inputs", {
  skip_on_cran()
  skip_if_not(identical(Sys.getenv("RUN_CONSCAPERTOOLS_INTEGRATION"), "true"))
  skip_if_not(identical(Sys.getenv("RUN_CONSCAPERTOOLS_SENSITIVITY"), "true"))
  jl_home <- Sys.getenv("CONSCAPERTOOLS_JL_HOME")
  skip_if_not(nzchar(jl_home))
  on.exit(conscape_julia_stop(), add = TRUE)
  r <- make_test_raster(n = 3, vals = 0.5, crs = "EPSG:3857")
  quality <- r
  terra::values(quality) <- (0:8) / 10
  run <- function(method, source = quality) {
    spec <- conscape_sensitivity("Q", unitless = FALSE, method = method)
    run_conscape(target_qualities = quality, source_qualities = source, affinities = r,
                 out_dir = tempfile(), jl_home = jl_home, landmark = 1L, metrics = NULL,
                 progress = FALSE, stop_julia = FALSE, sensitivity = spec)
  }
  x <- terra::values(run("analytical"), mat = FALSE)
  y <- terra::values(run("simulation"), mat = FALSE)
  expect_true(all(is.finite(x)) && all(is.finite(y)))
  expect_lt(max(abs(x - y)), 5e-6)
  expect_error(run("analytical", r), "equal source and target")

  # At theta = 1 the upstream movement derivative modifies its input
  # matrix. Every subsequent request should still see the original graph.
  survival <- function(wrt, method = "analytical") {
    spec <- conscape_sensitivity(wrt, unitless = FALSE, method = method)
    run_conscape(target_qualities = r, source_qualities = r, affinities = r,
                 out_dir = tempfile(), jl_home = jl_home, landmark = 1L, metrics = NULL,
                 connectivity_function = "survival", theta = 1, progress = FALSE,
                 stop_julia = FALSE, sensitivity = spec)
  }
  directions <- c("A", "C", "Q")
  forward <- survival(directions)
  reverse <- survival(rev(directions))
  simulated <- survival(directions, "simulation")
  for (layer in names(forward)) {
    estimate <- terra::values(forward[[layer]])
    expect_equal(estimate, terra::values(reverse[[layer]]))
    expect_lt(max(abs(estimate - terra::values(simulated[[layer]]))), 5e-6)
  }
})
