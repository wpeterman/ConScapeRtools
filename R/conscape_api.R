#' Map ConScapeRtools arguments to ConScape slots
#'
#' @description
#' Returns a lookup table that links each argument of [run_conscape()] and
#' [conscape_prep()] to the part of the ConScape model it fills in Julia. Use
#' it to translate between this package's argument names and the names used
#' in the ConScape documentation and papers.
#'
#' @details
#' ConScapeRtools follows ConScape's vocabulary. [run_conscape()] takes
#' `target_qualities`, `source_qualities`, `affinities`, and `distance_scale`,
#' and [conscape_prep()] takes the matching rasters as `r_target`, `r_src`,
#' and `r_mov`. The older names `hab_target`, `hab_src`, `mov_prob`, and
#' `exp_d` still work as deprecated aliases.
#'
#' In ConScape, the habitat rasters supply source and target qualities, and the
#' movement raster supplies affinities, which Julia converts into a sparse
#' graph of moves between neighboring cells. Movement costs come from the
#' affinities through a named transformation such as `"minuslog"` or through a
#' custom Julia function. Connected habitat and both betweenness measures are
#' computed in blocks of targets. See [run_conscape()] for the requests that
#' need a full `GridRSP` matrix instead.
#'
#' **How to read the table:** each row is one ConScape concept. Read across to
#' find the argument that sets it in [run_conscape()], the argument that sets
#' it in [conscape_prep()] (or a note that only [run_conscape()] sets it), and
#' the Julia object or function that receives the value.
#'
#' @return A data frame with one row per ConScape slot and four character
#'   columns:
#'   * `slot`: the ConScape name of the model component.
#'   * `run_conscape`: the [run_conscape()] argument that sets it, with any
#'     deprecated alias in parentheses.
#'   * `conscape_prep`: the [conscape_prep()] argument that sets it, or a note
#'     that the value is supplied to [run_conscape()] instead.
#'   * `julia`: the Julia expression or function that receives the value.
#' @seealso [run_conscape()], [conscape_prep()], [conscape_sensitivity()], and
#'   [ConScapeRtools-glossary] for definitions of each slot.
#' @examples
#' slots <- conscape_api_slots()
#' slots[, c("slot", "run_conscape", "conscape_prep")]
#' @export
conscape_api_slots <- function() {
  data.frame(
    slot = c(
      "target_qualities",
      "source_qualities",
      "affinities",
      "costs",
      "theta",
      "distance_scale",
      "landmark",
      "connectivity_function",
      "metrics",
      "sensitivity"
    ),
    run_conscape = c(
      "target_qualities (legacy: hab_target)",
      "source_qualities (legacy: hab_src)",
      "affinities (legacy: mov_prob)",
      "cost_function",
      "theta",
      "distance_scale (legacy: exp_d)",
      "landmark",
      "connectivity_function",
      "metrics",
      "sensitivity"
    ),
    conscape_prep = c(
      "r_target",
      "r_src",
      "r_mov",
      "cost_function in run_conscape()",
      "theta in run_conscape()",
      "distance_scale in run_conscape()",
      "landmark",
      "connectivity_function in run_conscape()",
      "metrics in run_conscape()",
      "sensitivity in run_conscape()"
    ),
    julia = c(
      "ConScape.Grid(target_qualities = ...)",
      "ConScape.Grid(source_qualities = ...)",
      "ConScape.Grid(affinities = ConScape.graph_matrix_from_raster(...))",
      "ConScape.Grid(costs = ...)",
      "ConScape.GridRSP(\u03b8 = ...) or streamed expected-cost and other RSP calculations",
      "distance_transformation = x -> exp(-x / distance_scale)",
      "ConScape.coarse_graining(g, landmark) placement and neighborhood sums",
      "ConScape.expected_cost / least_cost_distance / free_energy_distance / survival_probability / power_mean_proximity",
      "ConScape.connected_habitat / betweenness_kweighted / betweenness_qweighted / criticality",
      "ConScape.sensitivity or ConScape.sensitivity_simulation"
    ),
    stringsAsFactors = FALSE
  )
}

#' Specify sensitivity and elasticity outputs
#'
#' @description
#' Creates a sensitivity specification for the `sensitivity` argument of
#' [run_conscape()]. A sensitivity surface shows, cell by cell, how much a
#' landscape-wide connectivity summary would change if habitat quality,
#' movement affinity, or movement cost changed at that cell. Use these maps to
#' find where restoration or degradation would matter most for connectivity.
#'
#' Sensitivity needs a ConScape build that provides `ConScape.sensitivity`.
#' That build lives on the ConScape `sensitivity` branch and is not part of the
#' registered release. Install it once per machine with
#' [conscape_sensitivity_setup()].
#'
#' @details
#' # What is perturbed
#'
#' The `wrt` ("with respect to") argument names the local quantity that
#' changes:
#'
#' * `"Q"`: habitat quality at the cell.
#' * `"A"`: the affinities of the cell's graph edges, holding costs fixed.
#' * `"C"`: the costs of the cell's graph edges, holding affinities fixed.
#' * `"A&C=f(A)"`: affinity, with cost following through the chosen
#'   `cost_function` of [run_conscape()]. Because costs are derived from
#'   affinities, this linked form usually matches how a real change in
#'   permeability would act.
#' * `"C&A=f(C)"`: cost, with affinity following through the inverse of the
#'   cost function.
#'
#' Each requested value becomes one output layer, named by its form and
#' target: for example `elasticity_quality` for `"Q"` and
#' `elasticity_affinity_cost_linked` for `"A&C=f(A)"`. With
#' `unitless = FALSE` the prefix is `sensitivity_` instead of `elasticity_`.
#' The other names end in `affinity`, `cost`, and `cost_affinity_linked`.
#'
#' # How to read sensitivity and elasticity
#'
#' A sensitivity is the derivative of the landscape summary with respect to
#' the perturbed quantity at one cell, in summary units per unit of that
#' quantity. With the default `unitless = TRUE`, ConScape multiplies each
#' derivative by the current value of the perturbed quantity at the cell. The
#' result, an elasticity, is the response to a proportional change: raising
#' the quantity at a cell by 1 percent changes the landscape summary by about
#' 0.01 times the cell's elasticity, in the summary's own units. Elasticities
#' put quality, affinity, and cost on a common footing, so their maps can be
#' compared directly. Positive values mark cells where an increase would add
#' connectivity, and negative values mark cells where it would remove some.
#' A high value does not mean a cell is well connected now. It means the
#' landscape summary responds strongly to change there.
#'
#' `landscape_measure` chooses the summary. `"sum"` adds up the landscape
#' matrix, which is the total connected habitat over all source cells.
#' `"eigenanalysis"` uses its dominant eigenvalue, a summary related to
#' metapopulation capacity. Eigenvalue summaries depend on the whole
#' landscape, so they are hard to approximate with tiles.
#'
#' # Analytical or simulated derivatives
#'
#' The analytical method on the current sensitivity branch supports affinity
#' and cost derivatives with `connectivity_function = "expected_cost"`, or with
#' `"survival_probability"` or `"power_mean_proximity"` when `theta = 1`.
#' Analytical quality sensitivity with survival probability also needs
#' `theta = 1`. Analytical linked derivatives need `cost_function =
#' "minuslog"`, or `"inverse"` for `"A&C=f(A)"` only. Use
#' `method = "simulation"` for other connectivity settings, for the reverse
#' link with inverse costs, or to apply a custom proximity diagonal to quality
#' sensitivity or eigenanalysis. Simulation perturbs nodes or edges one at a
#' time and can need many graph solves, so try it on a small crop first.
#' Linked derivatives always need a named cost function, and the reverse link
#' cannot use the odds transformations because their inverses do not recover
#' the original affinities. [run_conscape()] checks these combinations before
#' it removes any output.
#'
#' # Tiled sensitivity
#'
#' With tiles, each tile computes the derivative of its own landscape
#' summary. [run_conscape()] trims the buffer from each tile before combining
#' them, so each cell takes the estimate from the tile whose center contains
#' it. Two preconditions apply:
#'
#' 1. Build the [conscape_prep()] object with `target_mode = "full"`. Center
#'    mode restricts each tile's targets to its center cells, which breaks
#'    ConScape's requirement that target quality equals source quality.
#'    [run_conscape()] refuses a center-mode prep when sensitivity is
#'    requested.
#' 2. Build the prep with `landmark = 1L`, so coarse graining leaves target
#'    quality equal to source quality.
#'
#' Even with both preconditions met, tiled sensitivity approximates the
#' landscape-level derivative. Use `landscape_measure = "sum"`, compare
#' results as the buffer grows, and run untiled when the landscape fits in a
#' single graph. `vignette("v04-sensitivity", package = "ConScapeRtools")`
#' walks through untiled and tiled sensitivity runs.
#'
#' @param wrt Character vector naming the perturbed quantities: any of `"Q"`
#'   (habitat quality), `"A"` (affinity), `"C"` (cost), `"A&C=f(A)"`
#'   (affinity with linked cost), and `"C&A=f(C)"` (cost with linked
#'   affinity). Duplicates are dropped. Default `c("Q", "A&C=f(A)")`, one
#'   habitat-quality layer and one linked-permeability layer.
#' @param landscape_measure Character string naming the landscape summary
#'   that is differentiated: `"sum"` (default), the total of the landscape
#'   matrix, or `"eigenanalysis"`, its dominant eigenvalue. Prefer `"sum"`
#'   for tiled runs.
#' @param unitless Logical. If `TRUE` (default), return elasticities, the
#'   response to a proportional change at each cell. If `FALSE`, return raw
#'   sensitivities, the response to a one-unit change.
#' @param method Character string. `"analytical"` (default) uses
#'   `ConScape.sensitivity` and computes exact derivatives in one pass.
#'   `"simulation"` uses `ConScape.sensitivity_simulation`, which perturbs
#'   nodes or edges one at a time. Simulation supports more settings but can
#'   be much slower.
#' @param one_out_of Positive integer. Simulation only: perturb one of every
#'   `one_out_of` nodes or edges to save time. Default `1L` perturbs all of
#'   them.
#' @param diagvalue Optional single number for the diagonal of the proximity
#'   matrix, the proximity of each cell to itself. `NULL` (default) keeps
#'   ConScape's diagonal. Analytical quality sensitivity and eigenanalysis
#'   ignore custom values, so use `method = "simulation"` when you need one.
#' @param target_equal_source Logical passed to ConScape. The current
#'   sensitivity implementation requires `TRUE` (default). [run_conscape()]
#'   also checks that the retained source and target qualities agree after
#'   masking and thresholding.
#' @param require_landmark_one Logical. If `TRUE` (default), [run_conscape()]
#'   requires `landmark = 1L` for sensitivity runs, so coarse graining cannot
#'   change target quality.
#'
#' @return An object of class `"ConScapeSensitivitySpec"`, a list with one
#'   element per argument after validation: `wrt` (unique values),
#'   `landscape_measure`, `unitless`, `method`, `one_out_of` (as an integer),
#'   `diagvalue`, `target_equal_source`, and `require_landmark_one`. Pass it
#'   to the `sensitivity` argument of [run_conscape()]. Its `print()` and
#'   `summary()` methods ([conscape_s3_methods]) list the settings.
#' @references
#' Kivimäki, I., Van Moorter, B., and Saerens, M. (2024). Sensitivity to
#' network perturbations in the randomized shortest paths framework: theory
#' and applications in ecological connectivity. *Journal of Physics:
#' Complexity*. \doi{10.1088/2632-072X/ad4841}
#' @seealso [run_conscape()], [conscape_sensitivity_setup()], and
#'   `vignette("v04-sensitivity", package = "ConScapeRtools")`.
#' @examples
#' # Default: elasticities for habitat quality and linked permeability
#' sens <- conscape_sensitivity()
#' sens
#'
#' # Raw (per-unit) sensitivity to affinity alone
#' raw_sens <- conscape_sensitivity(wrt = "A", unitless = FALSE)
#' summary(raw_sens)
#' @export
conscape_sensitivity <- function(wrt = c("Q", "A&C=f(A)"),
                                 landscape_measure = c("sum", "eigenanalysis"),
                                 unitless = TRUE,
                                 method = c("analytical", "simulation"),
                                 one_out_of = 1L,
                                 diagvalue = NULL,
                                 target_equal_source = TRUE,
                                 require_landmark_one = TRUE) {
  allowed_wrt <- c("A", "C", "Q", "C&A=f(C)", "A&C=f(A)")
  if (missing(wrt)) {
    wrt <- c("Q", "A&C=f(A)")
  }
  if (!is.character(wrt) || length(wrt) == 0L) {
    stop("wrt must be a non-empty character vector.", call. = FALSE)
  }
  bad_wrt <- setdiff(wrt, allowed_wrt)
  if (length(bad_wrt) > 0L) {
    stop(
      "Unsupported sensitivity wrt value(s): ",
      paste(bad_wrt, collapse = ", "),
      call. = FALSE
    )
  }

  landscape_measure <- match.arg(landscape_measure)
  method <- match.arg(method)

  if (!is.logical(unitless) || length(unitless) != 1L || is.na(unitless)) {
    stop("unitless must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(one_out_of) || length(one_out_of) != 1L ||
      is.na(one_out_of) || !is.finite(one_out_of) || one_out_of < 1 ||
      one_out_of > .Machine$integer.max || one_out_of != floor(one_out_of)) {
    stop("one_out_of must be a positive integer.", call. = FALSE)
  }
  if (!is.null(diagvalue) &&
      (!is.numeric(diagvalue) || length(diagvalue) != 1L || is.na(diagvalue))) {
    stop("diagvalue must be NULL or a single numeric value.", call. = FALSE)
  }

  for (flag in list(target_equal_source, require_landmark_one)) {
    if (!is.logical(flag) || length(flag) != 1L || is.na(flag)) {
      stop("target_equal_source and require_landmark_one must be TRUE or FALSE.", call. = FALSE)
    }
  }

  out <- list(
    wrt = unique(wrt),
    landscape_measure = landscape_measure,
    unitless = unitless,
    method = method,
    one_out_of = as.integer(one_out_of),
    diagvalue = diagvalue,
    target_equal_source = isTRUE(target_equal_source),
    require_landmark_one = isTRUE(require_landmark_one)
  )
  class(out) <- "ConScapeSensitivitySpec"
  out
}

normalize_conscape_sensitivity <- function(x) {
  if (is.null(x) || identical(x, FALSE)) {
    return(NULL)
  }
  if (identical(x, TRUE)) {
    return(conscape_sensitivity())
  }
  if (inherits(x, "ConScapeSensitivitySpec")) {
    return(x)
  }
  if (is.character(x)) {
    return(conscape_sensitivity(wrt = x))
  }
  stop(
    "sensitivity must be NULL, FALSE, TRUE, a character vector, or a ConScapeSensitivitySpec.",
    call. = FALSE
  )
}

# Validate the current sensitivity branch before Julia starts or files change.
# See assessment/sensitivity.jl for comparisons with finite differences.
validate_sensitivity_model <- function(spec, connectivity, cost, theta) {
  if (is.null(spec)) return(invisible(NULL))
  if (!isTRUE(spec$target_equal_source)) {
    stop("ConScape sensitivity requires target_equal_source = TRUE.", call. = FALSE)
  }
  linked <- any(spec$wrt %in% c("A&C=f(A)", "C&A=f(C)"))
  reverse <- "C&A=f(C)" %in% spec$wrt
  if (linked && grepl("->", cost, fixed = TRUE)) {
    stop("Linked sensitivity requires a named cost function. A custom cost matrix loses the link in ConScape.",
         call. = FALSE)
  }
  if (reverse && cost %in% c("odds_for", "odds_against")) {
    stop("ConScape's odds transformations do not invert each other for C&A=f(C).",
         call. = FALSE)
  }
  if (spec$method != "analytical") return(invisible(NULL))

  simulation <- ' Use conscape_sensitivity(..., method = "simulation") for finite differences.'
  if (connectivity == "survival_probability" && theta != 1) {
    stop("Analytical survival probability sensitivity requires theta = 1.", simulation,
         call. = FALSE)
  }
  if (any(spec$wrt != "Q") && connectivity != "expected_cost" &&
      !(connectivity %in% c("survival_probability", "power_mean_proximity") && theta == 1)) {
    stop("Analytical affinity and cost sensitivities require expected_cost or ",
         "survival_probability or power_mean_proximity at theta = 1.", simulation,
         call. = FALSE)
  }
  if (linked && (!cost %in% c("minuslog", "inverse") || (reverse && cost == "inverse"))) {
    stop("Analytical linked sensitivity requires minuslog, or inverse for A&C=f(A) only.",
         simulation, call. = FALSE)
  }
  if (!is.null(spec$diagvalue) && spec$diagvalue != 1 &&
      ("Q" %in% spec$wrt || spec$landscape_measure == "eigenanalysis")) {
    stop("ConScape ignores a custom diagvalue for analytical quality sensitivity or eigenanalysis.",
         simulation, call. = FALSE)
  }
  invisible(NULL)
}

normalize_conscape_metrics <- function(metrics) {
  if (is.null(metrics)) {
    return(character())
  }
  if (!is.character(metrics)) {
    stop("metrics must be a character vector or NULL.", call. = FALSE)
  }

  aliases <- c(
    fcon = "connected_habitat",
    functional_connectivity = "connected_habitat",
    connected_habitat = "connected_habitat",
    btwn = "betweenness_kweighted",
    betweenness = "betweenness_kweighted",
    betweenness_kweighted = "betweenness_kweighted",
    betweenness_qweighted = "betweenness_qweighted",
    criticality = "criticality"
  )

  normalized <- unname(aliases[metrics])
  missing_alias <- is.na(normalized)
  if (any(missing_alias)) {
    stop(
      "Unsupported metric(s): ",
      paste(metrics[missing_alias], collapse = ", "),
      call. = FALSE
    )
  }
  unique(normalized)
}

normalize_conscape_connectivity_function <- function(x) {
  if (!is.character(x) || length(x) != 1L || is.na(x)) {
    stop("connectivity_function must be a single character value.", call. = FALSE)
  }
  aliases <- c(
    expected_cost = "expected_cost",
    expected = "expected_cost",
    least_cost_distance = "least_cost_distance",
    least_cost = "least_cost_distance",
    free_energy_distance = "free_energy_distance",
    free_energy = "free_energy_distance",
    survival_probability = "survival_probability",
    survival = "survival_probability",
    power_mean_proximity = "power_mean_proximity",
    power_mean = "power_mean_proximity"
  )
  key <- tolower(trimws(x))
  out <- unname(aliases[key])
  if (is.na(out)) {
    stop("Unsupported connectivity_function: ", x, call. = FALSE)
  }
  out
}

normalize_conscape_cost_function <- function(x) {
  if (!is.character(x) || length(x) != 1L || is.na(x)) {
    stop("cost_function must be a single character value.", call. = FALSE)
  }
  key <- tolower(trimws(x))
  aliases <- c(
    minuslog = "minuslog",
    "-log" = "minuslog",
    "x -> -log(x)" = "minuslog",
    inverse = "inverse",
    inv = "inverse",
    "x -> inv(x)" = "inverse",
    odds_against = "odds_against",
    odds_for = "odds_for",
    expminus = "expminus"
  )
  out <- unname(aliases[key])
  if (!is.na(out)) {
    return(out)
  }
  if (grepl("->", x, fixed = TRUE)) {
    return(x)
  }
  stop("Unsupported cost_function: ", x, call. = FALSE)
}

conscape_cost_function_julia <- function(cost_function, adjacency_expr) {
  cost_function <- normalize_conscape_cost_function(cost_function)
  switch(
    cost_function,
    minuslog = "ConScape.MinusLog()",
    inverse = "ConScape.Inv()",
    odds_against = "ConScape.OddsAgainst()",
    odds_for = "ConScape.OddsFor()",
    expminus = "ConScape.ExpMinus()",
    paste0("ConScape.mapnz(", cost_function, ", ", adjacency_expr, ")")
  )
}

conscape_metric_specs <- function() {
  # mosaic_kind controls how run_conscape() reduces per-tile outputs into a
  # final mosaic via pick_mosaic_method() below:
  #   "additive"    -> each cell's untiled value is a sum over target cells j,
  #                    and centers tile the landscape disjointly, so per-tile
  #                    contributions sum across tiles (method = "sum" under
  #                    center mode; method = "mosaic" mean-fallback under
  #                    legacy full mode).
  #   "averageable" -> each tile produces a tile-local landscape-summary
  #                    quantity (sensitivity / elasticity surfaces). These
  #                    are NOT partial sums; mean-mosaic of overlapping
  #                    estimates is the appropriate reduction regardless of
  #                    target_mode.
  list(
    connected_habitat = list(
      id = "connected_habitat",
      dir = "fcon",
      prefix = "fcon",
      layer = "fcon",
      mosaic_kind = "additive"
    ),
    betweenness_kweighted = list(
      id = "betweenness_kweighted",
      dir = "btwn",
      prefix = "betweenness",
      layer = "btwn",
      mosaic_kind = "additive"
    ),
    betweenness_qweighted = list(
      id = "betweenness_qweighted",
      dir = "btwn_qweighted",
      prefix = "betweenness_qweighted",
      layer = "btwn_qweighted",
      mosaic_kind = "additive"
    ),
    criticality = list(
      id = "criticality",
      dir = "criticality",
      prefix = "criticality",
      layer = "criticality",
      mosaic_kind = "averageable"
    )
  )
}

conscape_sensitivity_id <- function(wrt, unitless) {
  base <- switch(
    wrt,
    Q = "quality",
    A = "affinity",
    C = "cost",
    "A&C=f(A)" = "affinity_cost_linked",
    "C&A=f(C)" = "cost_affinity_linked"
  )
  paste(if (unitless) "elasticity" else "sensitivity", base, sep = "_")
}

conscape_output_specs <- function(metrics, sensitivity = NULL) {
  metrics <- normalize_conscape_metrics(metrics)
  metric_catalog <- conscape_metric_specs()
  specs <- metric_catalog[metrics]

  sensitivity <- normalize_conscape_sensitivity(sensitivity)
  if (!is.null(sensitivity)) {
    sens_specs <- lapply(sensitivity$wrt, function(wrt) {
      id <- conscape_sensitivity_id(wrt, sensitivity$unitless)
      # Sensitivity / elasticity surfaces are tile-local landscape-summary
      # derivatives; their per-tile values are overlapping estimates of the
      # same quantity, not partial sums. They must always be mean-mosaicked
      # regardless of target_mode. pick_mosaic_method() honors this.
      list(id = id, dir = id, prefix = id, layer = id, wrt = wrt,
           mosaic_kind = "averageable")
    })
    names(sens_specs) <- vapply(sens_specs, `[[`, character(1), "id")
    specs <- c(specs, sens_specs)
  }

  if (length(specs) == 0L) {
    stop("At least one metric or sensitivity output must be requested.", call. = FALSE)
  }
  specs
}

# Pick the mosaic_conscape() reduction for a single output spec, given the
# tile prep's target_mode. Used by run_conscape() so different output layers
# in the same run can use different reductions (e.g., btwn = sum,
# elasticity_quality = mean) without the caller having to track this.
pick_mosaic_method <- function(spec, target_mode) {
  kind <- if (is.null(spec$mosaic_kind)) "additive" else spec$mosaic_kind
  if (identical(kind, "averageable")) {
    return("mosaic")  # mean: terra::mosaic(fun = "mean") inside mosaic_conscape()
  }
  # "additive" rows:
  if (identical(target_mode, "center")) "sum" else "mosaic"
}
