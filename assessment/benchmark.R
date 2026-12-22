# Run with Rscript --vanilla assessment/benchmark.R PATH_TO_008f903
# Time identical R-side workloads in alternating order, after checking results.
library(terra)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
load_helpers <- function(root) {
  env <- new.env(parent = globalenv())
  for (file in c("input_validation", "make_tiles", "window_design", "tile_triplets",
                 "conscape_prep", "validate_tiles", "mosaic_conscape")) {
    sys.source(file.path(root, "R", paste0(file, ".R")), envir = env)
  }
  env
}
versions <- list(before = load_helpers(args[1]), after = load_helpers("."))
benchmark <- function(label, fun, compare) {
  check <- lapply(versions, fun)
  stopifnot(compare(check$before, check$after))
  for (trial in 1:3) {
    for (version in if (trial %% 2) names(versions) else rev(names(versions))) {
      invisible(gc())
      t <- system.time(result <- fun(versions[[version]]), gcFirst = FALSE)
      cat(paste(label, version, trial, t[["elapsed"]], sep = ","), "\n", sep = "")
    }
  }
}

cat("case,version,trial,seconds\n")
large <- rast(nrows = 993, ncols = 1021, xmin = -200, xmax = 821,
              ymin = 100, ymax = 1093, crs = "EPSG:3857")
benchmark("plan_1024", function(pkg) {
  pkg$window_design(large, tile_d = 32, tile_trim = 7, landmark = 1L)
}, identical)
benchmark("layout_1024", function(pkg) {
  pkg$make_tiles(large, tile_d = 32, tile_trim = 7, landmark = 1L)
}, function(x, y) {
  identical(geom(x$cs_tiles), geom(y$cs_tiles)) && same.crs(x$cs_tiles, y$cs_tiles) &&
    identical(x[-1], y[-1])
})

set.seed(2718)
r <- rast(nrows = 153, ncols = 155, xmin = 0, xmax = 155,
          ymin = 0, ymax = 153, crs = "EPSG:3857")
values(r) <- runif(ncell(r), 0.2, 0.8)
target <- ifel(r < 0.35, NA, r)
prepare <- function(pkg) {
  pkg$conscape_prep(centersize = 40, buffer = 8, landmark = 1L,
                    r_target = target, r_mov = r, r_src = r, progress = FALSE)
}
benchmark("prep_16", prepare, function(x, y) {
  files <- function(prep) {
    paths <- list.files(prep$asc_dir, pattern = "[.]asc$", recursive = TRUE, full.names = TRUE)
    lapply(paths, readLines, warn = FALSE)
  }
  identical(x$tile_diagnostics, y$tile_diagnostics) && identical(files(x), files(y))
})
tiles <- prepare(versions$before)
for (method in c("sum", "mosaic", "merge")) {
  benchmark(paste0(method, "_16"), function(pkg) {
    pkg$mosaic_conscape(tiles$mov, tile_trim = 8, method = method, chunk_size = 4L)
  }, function(x, y) compareGeom(x, y) && identical(values(x, mat = FALSE), values(y, mat = FALSE)))
}
