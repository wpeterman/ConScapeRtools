#------------------------------------------------------------------------------
# Example data installed in inst/extdata. These files are read with
# system.file() rather than data(), so each topic documents a file.

#' Example movement affinity raster
#'
#' A raster of movement affinities for the example landscape used throughout
#' the help pages and vignettes. Each cell holds the relative ease of moving
#' into or through it, so larger values mean easier movement. Supply it as
#' `r_mov` in [conscape_prep()] and [tile_design()], or as `affinities` in
#' [run_conscape()].
#'
#' @format An ESRI ASCII grid (`affinity.asc`, with a `.prj` projection file)
#'   that [terra::rast()] reads as a single-layer `SpatRaster`:
#'   * 144 rows by 206 columns of 270 m cells, covering about 38.9 km north to
#'     south and 55.6 km east to west.
#'   * Projected in UTM zone 17N on the WGS84 datum, with units of meters.
#'   * Seven distinct affinity values between 0.0625 and 0.5. Most cells
#'     (about 77 percent) hold 1/3.
#'   * 349 missing (`NA`) cells, which ConScape treats as absent from the
#'     movement graph. The same cells are missing in [suitability.asc].
#'
#' @examples
#' f <- system.file("extdata", "affinity.asc", package = "ConScapeRtools")
#' affinity <- terra::rast(f)
#' affinity
#' terra::freq(affinity)   # cells in each affinity class
#' terra::plot(affinity, main = "Movement affinity")
#'
#' @seealso [suitability.asc] for the matching habitat-quality raster, and
#'   `vignette("v01-getting-started", package = "ConScapeRtools")` for an
#'   analysis that uses both.
#' @name affinity.asc
NULL

#' Example habitat-quality raster
#'
#' A raster of habitat suitability for the example landscape used throughout
#' the help pages and vignettes. Each cell holds a habitat-quality value, so
#' larger values mean better habitat. Supply it as both the source and target
#' quality: `r_src` and `r_target` in [conscape_prep()], or
#' `source_qualities` and `target_qualities` in [run_conscape()].
#'
#' @format An ESRI ASCII grid (`suitability.asc`, with a `.prj` projection
#'   file) that [terra::rast()] reads as a single-layer `SpatRaster`:
#'   * 144 rows by 206 columns of 270 m cells, aligned with [affinity.asc].
#'   * Projected in UTM zone 17N on the WGS84 datum, with units of meters.
#'   * Continuous values between about 0.005 and 0.449, with a median of
#'     about 0.155.
#'   * 349 missing (`NA`) cells, which ConScape treats as zero quality.
#'
#' @examples
#' f <- system.file("extdata", "suitability.asc", package = "ConScapeRtools")
#' habitat <- terra::rast(f)
#' habitat
#' terra::global(habitat, c("min", "mean", "max"), na.rm = TRUE)
#' terra::plot(habitat, main = "Habitat quality")
#'
#' @seealso [affinity.asc] for the matching movement raster.
#' @name suitability.asc
NULL

#' Example habitat-patch polygons
#'
#' A polygon shapefile of 171 habitat patches that fall within the extent of
#' the example rasters. No package function requires it. It is included so
#' you can try patch-based analyses, for example by converting the patches
#' to a target-quality raster with [terra::rasterize()].
#'
#' @format An ESRI shapefile (`patches.shp` with its `.shx`, `.dbf`, `.prj`,
#'   and `.cpg` companion files) that [terra::vect()] reads as a polygon
#'   `SpatVector`, projected in UTM zone 17N on the WGS84 datum
#'   (EPSG:32617). Patches range from about 0.31 to 4.98 square kilometers
#'   and cover about 109 square kilometers in total. The attribute table has
#'   four columns:
#'   * `Id`: numeric patch identifier.
#'   * `gridcode`: a numeric code that equals 81 for every patch.
#'   * `Shape_Leng`: patch perimeter in meters.
#'   * `Shape_Area`: patch area in square meters.
#'
#' @examples
#' f <- system.file("extdata", "patches.shp", package = "ConScapeRtools")
#' patches <- terra::vect(f)
#' patches
#' habitat <- terra::rast(system.file("extdata", "suitability.asc",
#'                                    package = "ConScapeRtools"))
#' terra::plot(habitat, main = "Habitat patches over habitat quality")
#' terra::plot(patches, add = TRUE, border = "black")
#'
#' @seealso [suitability.asc], [affinity.asc]
#' @name patches.shp
NULL
