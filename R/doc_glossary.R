#' Glossary of terms used in ConScapeRtools
#'
#' @description
#' Plain-language definitions of the terms used across the ConScapeRtools help
#' pages and vignettes, in alphabetical order. Each entry names the argument
#' that carries the idea and the page that explains it in more depth.
#'
#' @details
#' * **Affinity**: the relative ease or probability of moving from a cell to
#'   its neighbors. Larger values mean easier movement. ConScape builds its
#'   movement graph from the affinity raster, supplied as `affinities` in
#'   [run_conscape()] or `r_mov` in [conscape_prep()]. A resistance surface,
#'   where larger values mean harder movement, must be converted to an
#'   affinity surface before use.
#' * **Betweenness** (`btwn`): for each cell, the amount of movement among all
#'   source and target pairs that passes through it, weighted by source
#'   quality, target quality, and their proximity. High values mark cells that
#'   channel movement, such as corridors and pinch points. ConScapeRtools
#'   computes the k-weighted form by default (`"betweenness_kweighted"`). See
#'   [run_conscape()].
#' * **Buffer** (`buffer`, `tile_trim`): the margin of landscape around a tile
#'   center that ConScape uses as context. Sources and movement paths in the
#'   buffer contribute to the tile's result. `buffer` is measured in cells and
#'   `tile_trim` in map units. See [tile_design()] and
#'   `vignette("v02-tile-design", package = "ConScapeRtools")`.
#' * **Center** (`centersize`, `tile_d`): the interior of a tile. In center
#'   target mode, only center cells act as targets, and the centers of
#'   neighboring tiles cover the landscape without overlapping. `centersize`
#'   is measured in cells and `tile_d` in map units.
#' * **Center target mode** (`target_mode = "center"`): the default tiled
#'   design. Each cell is a target in exactly one tile, so tile outputs are
#'   added together (a sum mosaic) to rebuild the landscape-wide result. See
#'   [conscape_prep()].
#' * **Coarse graining** (`landmark`): a way to reduce computation by
#'   summing target quality within each `landmark` by `landmark` block of cells
#'   and placing that total on one landmark cell in the block. It divides the
#'   number of targets by about `landmark^2`. `landmark = 1L` turns coarse
#'   graining off.
#' * **Connected habitat** (`fcon`): for each source cell, its source quality
#'   multiplied by the proximity-weighted sum of target quality it can reach.
#'   High values mark high-quality habitat that is well connected to other
#'   habitat. See [run_conscape()].
#' * **Cost function** (`cost_function`): the transformation that converts an
#'   affinity on a graph edge into a movement cost. The default, `"minuslog"`,
#'   uses the negative logarithm, so the most likely moves are the cheapest.
#' * **Criticality**: the drop in total connected habitat when one cell is
#'   removed from the landscape. It is expensive because it repeats the
#'   connectivity calculation for every removed cell. See
#'   `vignette("v04-sensitivity", package = "ConScapeRtools")`.
#' * **Distance scale** (`distance_scale`): the scale of the exponential
#'   function that turns an expected cost into a proximity,
#'   `exp(-cost / distance_scale)`. It is measured in cost units, not map
#'   units. Larger values make proximity decline more slowly. [tile_design()]
#'   calibrates it from a maximum movement distance.
#' * **Elasticity**: a sensitivity multiplied by the current value of the
#'   perturbed quantity at the cell. It describes the response of a
#'   landscape-level summary, in the summary's own units, to a proportional
#'   change at one cell: a 1 percent increase changes the summary by about
#'   0.01 times the elasticity. Elasticities for quality and for affinity can
#'   therefore be compared directly. See [conscape_sensitivity()].
#' * **Expected cost**: the average cost of the paths that an RSP walker takes
#'   between two cells. It is the default `connectivity_function`, and it
#'   generalizes the two most common ecological distances, the least-cost
#'   distance and the resistance distance of circuit theory.
#' * **Full target mode** (`target_mode = "full"`): every cell of a buffered
#'   tile acts as a target. Each tile's buffer is trimmed and the tile centers
#'   are combined (`method = "mosaic"` in [mosaic_conscape()]). The result is
#'   a tile-local approximation. Tiled sensitivity and tiled criticality
#'   require this mode.
#' * **Landmark**: see *coarse graining*.
#' * **Mosaic**: the step that reassembles tile outputs into one raster.
#'   [mosaic_conscape()] adds overlapping values (`"sum"`), or trims each
#'   tile's buffer and then averages (`"mosaic"`) or keeps the first value
#'   (`"merge"`) where tiles still overlap.
#' * **Overlap area factor**: the area of a tile with its buffer divided by
#'   the area of its center, `(centersize + 2 * buffer)^2 / centersize^2`. It
#'   measures how much context each tile repeats. A value of 2 means each tile
#'   loads twice the area it keeps.
#' * **Proximity**: a value between 0 and 1 that declines with the ecological
#'   distance between two cells. ConScapeRtools computes it as
#'   `exp(-expected_cost / distance_scale)` unless the connectivity function
#'   already returns a proximity.
#' * **Quality** (source and target): the habitat value of a cell as a place
#'   where movement starts (source quality) or ends (target quality). The two
#'   rasters are often the same layer.
#' * **Randomized shortest path (RSP)**: a movement model in which a walker
#'   considers all paths between two cells and favors cheaper ones. The
#'   parameter `theta` sets how strongly it favors them.
#' * **Sensitivity**: the rate at which a landscape-level connectivity summary
#'   changes when habitat quality, affinity, or cost changes at one cell. See
#'   [conscape_sensitivity()].
#' * **Theta** (`theta`): the RSP parameter that sets how random movement is.
#'   Values near 0 approach a random walk, and large values approach the
#'   single least-cost path.
#' * **Tile**: a rectangular piece of the landscape, made of a center and its
#'   buffer, that ConScape solves as an independent problem. See
#'   [conscape_prep()].
#' * **Trim threshold** (`trim_threshold`): the proximity on the ideal-habitat
#'   calibration landscape at which [tile_design()] places the edge of the
#'   buffer. Smaller values give wider buffers.
#' * **Truncation error**: the difference between a tiled and an untiled
#'   result caused by sources, targets, and paths that lie outside a tile's
#'   buffer. Check it with a buffer sweep, as shown in
#'   `vignette("v03-validation-performance", package = "ConScapeRtools")`.
#' * **Workload proxy**: a relative count of source and target cell pairs
#'   across all tiles. It ranks tile designs by size but does not predict run
#'   time. See [window_design_scenarios()].
#'
#' @seealso [ConScapeRtools-package] for an overview of the package, and
#'   `vignette("v01-getting-started", package = "ConScapeRtools")` to get
#'   started.
#' @name ConScapeRtools-glossary
NULL
