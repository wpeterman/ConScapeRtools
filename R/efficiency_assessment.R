#' Compare the workload of prepared tile sets
#'
#' @description
#' `conscape_efficiency_assessment()` counts the cells that ConScape will
#' work on in one or more tile sets from [conscape_prep()], and reports how
#' much each set reduces that work relative to a reference. Use it to compare
#' designs, or target modes, before starting a long Julia run.
#'
#' @param ... One or more `"ConScapeRtools_prep"` objects. Argument names
#'   become scenario labels; unnamed objects are labeled `"prep_1"`,
#'   `"prep_2"`, and so on, in the order supplied.
#' @param reference Position (integer) or label (character) of the scenario
#'   that the reduction columns compare against. Default `1L`, the first prep
#'   object.
#'
#' @details
#' The cost of a randomized shortest-path solve grows with the number of
#' cells in the movement graph and the number of target cells. In each tile,
#' the main cost is solving `Z = (I - W) \ I_target`, where `Z` has one
#' column per positive target cell. The function sums cell counts from each
#' prep object's `tile_diagnostics`, using written tiles only, and reports
#' two workload proxies:
#'
#' * `estimated_source_target_cells` is the sum over tiles of positive
#'   movement cells times the targets ConScape actually solves for: the
#'   center targets under `target_mode = "center"`, or all buffered targets
#'   under `target_mode = "full"`.
#' * `estimated_output_source_target_cells` is the sum over tiles of positive
#'   movement cells times positive output targets. Output targets are the
#'   center cells under `"center"` and all buffered targets under `"full"`, so
#'   the two proxies are equal for full-mode preps.
#'
#' Both proxies count cells before coarse graining. They rank designs by
#' relative work and do not predict run time or peak memory.
#'
#' Similarly, `positive_target_cells` counts positive cells in the buffered
#' target tiles, and `positive_output_target_cells` counts the positive target
#' cells written to disk for ConScape. They differ under `"center"` and are
#' equal under `"full"`.
#'
#' @return
#' A data frame of class `c("ConScapeEfficiencyAssessment", "data.frame")`
#' with one row per prep object and these columns:
#'
#' * `scenario`, `target_mode`, `n_tiles`, `landmark`, `tile_trim`,
#'   `centersize`, `buffer`: the label and geometry of each prep object.
#' * `tile_cells_total`: cells in all buffered tiles, including `NA` padding.
#' * `positive_target_cells`, `positive_output_target_cells`,
#'   `positive_source_cells`, `positive_movement_cells`: positive cells
#'   summed over tiles.
#' * `finite_target_cells`, `finite_output_target_cells`,
#'   `finite_source_cells`, `finite_movement_cells`: non-missing cells summed
#'   over tiles.
#' * `max_tile_positive_target_cells`, `max_tile_positive_output_target_cells`,
#'   `max_tile_positive_movement_cells`: the largest count in any one tile,
#'   which drives memory per tile.
#' * `estimated_source_target_cells`, `estimated_output_source_target_cells`:
#'   the workload proxies described in Details.
#' * `target_cell_reduction`, `output_target_cell_reduction`,
#'   `source_target_work_reduction`, `output_source_target_work_reduction`:
#'   one minus the ratio to the reference scenario. A value of `0.25` means 25
#'   percent less than the reference, and a negative value means more. The
#'   reference row is always 0, and a column is `NA` when the reference value
#'   is 0.
#'
#' **How to read the output.** Look first at `source_target_work_reduction`,
#' which compares the work each design asks ConScape to do. Then check
#' `max_tile_positive_movement_cells` and
#' `max_tile_positive_output_target_cells`, because the largest tile sets
#' the memory each worker needs. Overlapping buffers count their cells once
#' per tile, so totals can exceed the number of cells in the raster.
#'
#' @export
#' @examples
#' # Two tiny tile sets that differ only in buffer width.
#' r <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 4,
#'                  ymin = 0, ymax = 4)
#' terra::values(r) <- 1
#' prep_a <- conscape_prep(
#'   tile_d = 2, tile_trim = 0,
#'   asc_dir = tempfile("prep-a-"),
#'   r_target = r, r_mov = r, r_src = r,
#'   clear_dir = TRUE, landmark = 1L, progress = FALSE
#' )
#' prep_b <- conscape_prep(
#'   centersize = 2, buffer = 1,
#'   asc_dir = tempfile("prep-b-"),
#'   r_target = r, r_mov = r, r_src = r,
#'   clear_dir = TRUE, landmark = 1L, progress = FALSE
#' )
#' conscape_efficiency_assessment(no_buffer = prep_a, buffer_1 = prep_b)
#'
#' \donttest{
#' # Full versus center targets on the example landscape.
#' habitat <- terra::rast(system.file("extdata", "suitability.asc",
#'                                    package = "ConScapeRtools"))
#' affinity <- terra::rast(system.file("extdata", "affinity.asc",
#'                                     package = "ConScapeRtools"))
#' full <- conscape_prep(
#'   tile_d = 10800, tile_trim = 2700,
#'   asc_dir = tempfile("prep-full-"),
#'   r_target = habitat, r_mov = affinity, r_src = habitat,
#'   landmark = 10L, target_mode = "full", progress = FALSE
#' )
#' center <- conscape_prep(
#'   tile_d = 10800, tile_trim = 2700,
#'   asc_dir = tempfile("prep-center-"),
#'   r_target = habitat, r_mov = affinity, r_src = habitat,
#'   landmark = 10L, target_mode = "center", progress = FALSE
#' )
#' conscape_efficiency_assessment(full = full, center = center)
#' }
#'
#' @seealso [conscape_prep()], [window_design_scenarios()], and
#'   `vignette("v02-tile-design", package = "ConScapeRtools")`.
conscape_efficiency_assessment <- function(..., reference = 1L) {
  preps <- list(...)
  if (length(preps) == 0L) {
    stop("Supply at least one ConScapeRtools_prep object.", call. = FALSE)
  }

  labels <- names(preps)
  if (is.null(labels)) {
    labels <- rep("", length(preps))
  }
  missing_labels <- is.na(labels) | !nzchar(labels)
  labels[missing_labels] <- paste0("prep_", which(missing_labels))

  summaries <- Map(function(prep, label) {
    if (!inherits(prep, "ConScapeRtools_prep")) {
      stop("All inputs must be ConScapeRtools_prep objects.", call. = FALSE)
    }
    diagnostics <- prep$tile_diagnostics
    if (is.null(diagnostics)) {
      diagnostics <- prep$tile_validation$diagnostics
    }
    if (is.null(diagnostics) || !is.data.frame(diagnostics)) {
      stop(
        "Prep object does not include tile diagnostics. Recreate it with the current conscape_prep().",
        call. = FALSE
      )
    }

    required <- c(
      "ncell",
      "n_positive_target",
      "n_positive_source",
      "n_positive_move",
      "n_finite_target",
      "n_finite_source",
      "n_finite_move"
    )
    missing <- setdiff(required, names(diagnostics))
    if (length(missing) > 0L) {
      stop("Prep diagnostics are missing columns: ", paste(missing, collapse = ", "), call. = FALSE)
    }

    if (!("n_positive_output_target" %in% names(diagnostics))) {
      diagnostics$n_positive_output_target <- diagnostics$n_positive_target
    }
    if (!("n_finite_output_target" %in% names(diagnostics))) {
      diagnostics$n_finite_output_target <- diagnostics$n_finite_target
    }

    if ("written" %in% names(diagnostics)) {
      diagnostics <- diagnostics[!is.na(diagnostics$written) & diagnostics$written, , drop = FALSE]
    }
    if (!nrow(diagnostics)) stop("Prep object has no written tile diagnostics.", call. = FALSE)

    # Choose which target count drives the backend-work proxy: with the
    # corrected center mode the backend solves Z over center-only targets, so
    # the proxy should use n_positive_output_target there.
    target_mode_for_work <- if (is.null(prep$target_mode)) "full" else prep$target_mode
    backend_target_count <- if (identical(target_mode_for_work, "center")) {
      diagnostics$n_positive_output_target
    } else {
      diagnostics$n_positive_target
    }
    estimated_source_target_cells <- sum(
      diagnostics$n_positive_move * backend_target_count,
      na.rm = TRUE
    )
    estimated_output_source_target_cells <- sum(
      diagnostics$n_positive_move * diagnostics$n_positive_output_target,
      na.rm = TRUE
    )
    data.frame(
      scenario = label,
      target_mode = if (is.null(prep$target_mode)) NA_character_ else prep$target_mode,
      n_tiles = length(prep$tile_num),
      landmark = prep$landmark,
      tile_trim = prep$tile_trim,
      centersize = if (is.null(prep$centersize)) NA_integer_ else prep$centersize,
      buffer = if (is.null(prep$buffer)) NA_integer_ else prep$buffer,
      tile_cells_total = sum(diagnostics$ncell, na.rm = TRUE),
      positive_target_cells = sum(diagnostics$n_positive_target, na.rm = TRUE),
      positive_output_target_cells = sum(diagnostics$n_positive_output_target, na.rm = TRUE),
      positive_source_cells = sum(diagnostics$n_positive_source, na.rm = TRUE),
      positive_movement_cells = sum(diagnostics$n_positive_move, na.rm = TRUE),
      finite_target_cells = sum(diagnostics$n_finite_target, na.rm = TRUE),
      finite_output_target_cells = sum(diagnostics$n_finite_output_target, na.rm = TRUE),
      finite_source_cells = sum(diagnostics$n_finite_source, na.rm = TRUE),
      finite_movement_cells = sum(diagnostics$n_finite_move, na.rm = TRUE),
      max_tile_positive_target_cells = max(diagnostics$n_positive_target, na.rm = TRUE),
      max_tile_positive_output_target_cells = max(diagnostics$n_positive_output_target, na.rm = TRUE),
      max_tile_positive_movement_cells = max(diagnostics$n_positive_move, na.rm = TRUE),
      estimated_source_target_cells = estimated_source_target_cells,
      estimated_output_source_target_cells = estimated_output_source_target_cells,
      stringsAsFactors = FALSE
    )
  }, preps, labels)

  out <- do.call(rbind, summaries)
  rownames(out) <- NULL

  if (!is.character(reference) &&
      (!is.numeric(reference) || length(reference) != 1L || is.na(reference) ||
       !is.finite(reference) || reference > .Machine$integer.max ||
       reference != floor(reference))) {
    stop("reference must identify one supplied prep object.", call. = FALSE)
  }
  reference_idx <- if (is.character(reference)) {
    match(reference, out$scenario)
  } else {
    as.integer(reference)
  }
  if (length(reference_idx) != 1L || is.na(reference_idx) ||
      reference_idx < 1L || reference_idx > nrow(out)) {
    stop("reference must identify one supplied prep object.", call. = FALSE)
  }

  ref_targets <- out$positive_target_cells[reference_idx]
  ref_output_targets <- out$positive_output_target_cells[reference_idx]
  ref_work <- out$estimated_source_target_cells[reference_idx]
  ref_output_work <- out$estimated_output_source_target_cells[reference_idx]
  out$target_cell_reduction <- if (ref_targets > 0) {
    1 - out$positive_target_cells / ref_targets
  } else {
    NA_real_
  }
  out$output_target_cell_reduction <- if (ref_output_targets > 0) {
    1 - out$positive_output_target_cells / ref_output_targets
  } else {
    NA_real_
  }
  out$source_target_work_reduction <- if (ref_work > 0) {
    1 - out$estimated_source_target_cells / ref_work
  } else {
    NA_real_
  }
  out$output_source_target_work_reduction <- if (ref_output_work > 0) {
    1 - out$estimated_output_source_target_cells / ref_output_work
  } else {
    NA_real_
  }

  class(out) <- c("ConScapeEfficiencyAssessment", class(out))
  out
}
