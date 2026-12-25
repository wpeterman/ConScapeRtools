## Functions from `ConScapeR` package

# Track sessions started through ConScapeRtools without reading or modifying
# JuliaConnectoR's private namespace state.
.conscape_state <- new.env(parent = emptyenv())
.conscape_state$julia_started <- FALSE

restore_conscape_envvar <- function(name, value) {
  if (is.na(value)) {
    Sys.unsetenv(name)
  } else {
    do.call(Sys.setenv, stats::setNames(list(value), name))
  }
  invisible(NULL)
}

# Re-including identical source invalidates Julia methods on a reused session.
# Keep one source stamp per helper in each process. Reading the small file also
# detects local edits that keep the same path, timestamp and length.
conscape_include <- function(file, workers = NULL) {
  path <- normalizePath(system.file("extdata", file, package = "ConScapeRtools",
                                    mustWork = TRUE), winslash = "/")
  key <- paste0("_csrt_", tools::file_path_sans_ext(file), "_source")
  prefix <- if (length(workers)) {
    paste0("@everywhere [1, ", paste(workers, collapse = ", "), "] ")
  } else ""
  paste0(prefix, 'let path = raw"', path, '"\n',
         '  source = read(path, String)\n',
         '  if !isdefined(Main, :', key, ') || Main.', key, ' != (path, source)\n',
         '    Base.include_string(Main, source, path)\n',
         '    global ', key, ' = (path, source)\n',
         '  end\n  nothing\nend')
}

juliaCall_conscape <- function(...) {
  juliaCall(...)
}

stop_conscape_julia <- function() {
  invisible(gc())
  try(stopJulia(), silent = TRUE)
  .conscape_state$julia_started <- FALSE
  invisible(NULL)
}

conscape_julia_exe <- function(jl_home) {
  candidates <- c(
    file.path(jl_home, "julia.exe"),
    file.path(jl_home, "julia"),
    jl_home
  )
  candidates[file.exists(candidates)][1]
}

default_conscape_dev_project <- function() {
  file.path(tools::R_user_dir("ConScapeRtools", which = "cache"),
            "julia", "conscape_dev")
}

run_julia_command <- function(command, args = character(), stdout = TRUE, stderr = TRUE) {
  # R's Linux library search path can override Julia's bundled libraries.
  # Match JuliaConnectoR's default, scoped to the child process only.
  env <- if (Sys.info()[["sysname"]] == "Linux") "LD_LIBRARY_PATH=''" else character()
  # system2 quotes the executable, but callers must quote individual arguments.
  system2(command, args = shQuote(args), stdout = stdout, stderr = stderr, env = env)
}

prepare_conscape_dev_project <- function(jl_home,
                                         dev_project,
                                         install_dev_conscape,
                                         dev_conscape_rev,
                                         dev_conscape_url) {
  if (isFALSE(install_dev_conscape) && is.null(dev_project)) {
    return(NULL)
  }

  project <- if (is.null(dev_project)) default_conscape_dev_project() else dev_project
  if (isTRUE(install_dev_conscape)) {
    project <- conscape_dev_backend_setup(
      jl_home = jl_home,
      project = project,
      rev = dev_conscape_rev,
      url = dev_conscape_url,
      quiet = TRUE
    )
  } else if (!dir.exists(project)) {
    stop(
      "dev_project does not exist. Run conscape_dev_backend_setup() first, ",
      "or set install_dev_conscape = TRUE.",
      call. = FALSE
    )
  } else {
    project <- normalizePath(project, winslash = "/", mustWork = TRUE)
  }

  current_project <- Sys.getenv("JULIA_PROJECT", unset = "")
  current_project <- if (nzchar(current_project)) {
    normalizePath(current_project, winslash = "/", mustWork = FALSE)
  } else {
    ""
  }
  if (!identical(current_project, project)) {
    if (conscape_julia_status()) {
      stop_conscape_julia()
    }
    Sys.setenv(JULIA_PROJECT = project)
  }
  project
}

#' Start, check, and stop Julia, and install ConScape builds
#'
#' @description
#' ConScapeRtools runs ConScape in a Julia session that it opens through the
#' `JuliaConnectoR` package. These helpers manage that session:
#'
#' * `conscape_julia_start()` starts Julia and confirms that ConScape and its
#'   helper packages load.
#' * `conscape_julia_status()` reports whether a session started by
#'   ConScapeRtools is open.
#' * `conscape_julia_stop()` closes that session.
#'
#' Two opt-in helpers change a Julia environment and may download packages:
#'
#' * `conscape_sensitivity_setup()` installs the ConScape build needed for
#'   sensitivity outputs.
#' * `conscape_dev_backend_setup()` prepares a separate project for the
#'   experimental development backend, which is disabled in this release.
#'
#' @param jl_home Character string giving the path to the `bin` directory that
#'   holds the Julia executable, for example
#'   `"C:/Users/you/AppData/Local/Programs/Julia-1.12.6/bin"`. Run
#'   `Sys.BINDIR` in Julia to print it.
#' @param install_libraries Logical. If `TRUE`, run `Pkg.add("ConScape")` in
#'   the active Julia environment before loading the required packages. This
#'   installs or updates the registered ConScape release and may download
#'   files. If you installed the sensitivity build, it may switch ConScape back
#'   to the registered release, so rerun `conscape_sensitivity_setup()`
#'   afterward. Default `FALSE` only checks that the packages load.
#' @param restart Logical. If `TRUE`, stop any existing session before
#'   starting a new one. Use it after changing the Julia path, thread counts,
#'   or distributed-worker settings. Default `FALSE` reuses an open session.
#' @param quiet Logical. If `TRUE`, suppress routine setup messages. Default
#'   `FALSE`.
#' @param project Directory for the dedicated Julia project used by
#'   `conscape_dev_backend_setup()`. Default `NULL` uses a folder in the
#'   package's user cache directory ([tools::R_user_dir()]).
#' @param rev Git branch, tag, or commit of ConScape.jl to install.
#'   `conscape_sensitivity_setup()` defaults to the `"sensitivity"` branch.
#'   `conscape_dev_backend_setup()` defaults to the audited development commit
#'   `"9aa05cc0b0c22b9d815d3051925010a2344eada0"` on the `alg_efficiency`
#'   branch, retained for upstream investigation only.
#' @param url Git URL of the ConScape.jl repository. Default
#'   `"https://github.com/ConScape/ConScape.jl"`.
#' @param force Logical. If `TRUE`, remove the existing ConScape dependency
#'   before adding the requested revision. Use it when an older pinned
#'   ConScape will not move to the branch build. Default `FALSE`.
#'
#' @details
#' # Reusing a session
#'
#' Starting Julia and compiling ConScape takes time, often longer than a small
#' analysis. [tile_design()] and [run_conscape()] stop Julia when they finish
#' unless you pass `stop_julia = FALSE`. To reuse one session across several
#' calls, start it once with `conscape_julia_start()`, pass
#' `stop_julia = FALSE` to each call, and finish with `conscape_julia_stop()`.
#' Settings such as `JULIA_NUM_THREADS` are fixed when Julia starts, so
#' restart Julia after changing them or after an error that may have left the
#' session in an uncertain state.
#'
#' `conscape_julia_status()` reports only sessions started through
#' ConScapeRtools. It does not inspect or alter private `JuliaConnectoR`
#' state.
#'
#' # Installing the sensitivity build
#'
#' `conscape_sensitivity_setup()` installs the ConScape `sensitivity` branch
#' into the default Julia environment in a separate Julia process, then checks
#' that `ConScape.sensitivity` and `ConScape.sensitivity_simulation` exist.
#' You need it only for sensitivity outputs. The registered ConScape 0.3.0
#' release already supplies `criticality` and `betweenness_qweighted`.
#' ConScapeRtools never installs or swaps Julia packages during a normal
#' [run_conscape()] call.
#'
#' On Linux, the command-line setup helpers start Julia with an empty
#' `LD_LIBRARY_PATH`, so R's library paths cannot override the libraries
#' bundled with Julia. This matches `JuliaConnectoR`'s default for normal
#' sessions and leaves the calling R process unchanged.
#'
#' @return
#' * `conscape_julia_start()` and `conscape_julia_stop()` return `NULL`
#'   invisibly. They are called for their side effects.
#' * `conscape_julia_status()` returns `TRUE` when ConScapeRtools recorded a
#'   successful start without a later stop, and `FALSE` otherwise.
#' * `conscape_sensitivity_setup()` returns, invisibly, the installed ConScape
#'   version string, such as `"0.3.0"`.
#' * `conscape_dev_backend_setup()` returns the normalized path of the Julia
#'   project it prepared.
#'
#' @seealso [run_conscape()], [tile_design()], [conscape_sensitivity()], and
#'   `vignette("v01-getting-started", package = "ConScapeRtools")` for
#'   installation steps.
#'
#' @examples
#' # This check does not start Julia.
#' conscape_julia_status()
#'
#' \dontrun{
#' jl_home <- "/path/to/julia/bin"   # Sys.BINDIR in Julia
#'
#' # Confirm an existing Julia and ConScape installation.
#' conscape_julia_start(jl_home)
#' conscape_julia_status()           # TRUE while the session is open
#' conscape_julia_stop()
#'
#' # Installation is explicit and may download packages.
#' conscape_julia_start(jl_home, install_libraries = TRUE)
#' conscape_julia_stop()
#'
#' # Opt-in helpers that modify Julia environments.
#' conscape_sensitivity_setup(jl_home)
#' conscape_dev_backend_setup(jl_home)
#' }
#'
#' @name conscape-julia
#' @aliases conscape_julia_start
#' @aliases conscape_julia_stop
#' @aliases conscape_julia_status
#' @aliases conscape_dev_backend_setup
#' @aliases conscape_sensitivity_setup
NULL

#' @rdname conscape-julia
#' @export
conscape_julia_start <- function(jl_home,
                                 install_libraries = FALSE,
                                 restart = FALSE,
                                 quiet = FALSE) {
  if (!is.character(jl_home) || length(jl_home) != 1L || is.na(jl_home) ||
      !nzchar(jl_home)) {
    stop("jl_home must be a single non-empty character string.", call. = FALSE)
  }
  if (!is.logical(install_libraries) || length(install_libraries) != 1L ||
      is.na(install_libraries)) {
    stop("install_libraries must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(restart) || length(restart) != 1L || is.na(restart)) {
    stop("restart must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(quiet) || length(quiet) != 1L || is.na(quiet)) {
    stop("quiet must be TRUE or FALSE.", call. = FALSE)
  }

  if (isTRUE(restart)) {
    stop_conscape_julia()
  }

  old_bindir <- Sys.getenv("JULIA_BINDIR", unset = NA_character_)
  on.exit(restore_conscape_envvar("JULIA_BINDIR", old_bindir), add = TRUE)
  Sys.setenv(JULIA_BINDIR = jl_home)
  if (!suppressMessages(juliaSetupOk())) {
    stop("Check that the path to the Julia binary directory is correct", call. = FALSE)
  }

  setup_call <- function() ConScapeR_setup(jl_home, install_libraries = install_libraries)
  if (isTRUE(quiet)) {
    invisible(suppressMessages(setup_call()))
  } else {
    invisible(setup_call())
  }
  .conscape_state$julia_started <- TRUE
  invisible(NULL)
}

#' @rdname conscape-julia
#' @export
conscape_julia_stop <- function() {
  stop_conscape_julia()
}

#' @rdname conscape-julia
#' @export
conscape_julia_status <- function() {
  isTRUE(.conscape_state$julia_started)
}

#' @rdname conscape-julia
#' @export
conscape_dev_backend_setup <- function(jl_home,
                                       project = NULL,
                                       rev = "9aa05cc0b0c22b9d815d3051925010a2344eada0",
                                       url = "https://github.com/ConScape/ConScape.jl",
                                       force = FALSE,
                                       quiet = FALSE) {
  if (!is.character(jl_home) || length(jl_home) != 1L || is.na(jl_home) ||
      !nzchar(jl_home)) {
    stop("jl_home must be a single non-empty character string.", call. = FALSE)
  }
  if (is.null(project)) {
    project <- default_conscape_dev_project()
  }
  if (!is.character(project) || length(project) != 1L || is.na(project) ||
      !nzchar(project)) {
    stop("project must be NULL or a single non-empty character string.", call. = FALSE)
  }
  if (!is.character(rev) || length(rev) != 1L || is.na(rev) || !nzchar(rev)) {
    stop("rev must be a single non-empty character string.", call. = FALSE)
  }
  if (!is.character(url) || length(url) != 1L || is.na(url) || !nzchar(url)) {
    stop("url must be a single non-empty character string.", call. = FALSE)
  }
  if (!is.logical(force) || length(force) != 1L || is.na(force)) {
    stop("force must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(quiet) || length(quiet) != 1L || is.na(quiet)) {
    stop("quiet must be TRUE or FALSE.", call. = FALSE)
  }

  julia <- conscape_julia_exe(jl_home)
  if (is.na(julia) || !nzchar(julia)) {
    stop("Check that the path to the Julia binary directory is correct", call. = FALSE)
  }

  dir.create(project, recursive = TRUE, showWarnings = FALSE)
  project <- normalizePath(project, winslash = "/", mustWork = TRUE)

  setup_script <- tempfile("conscape_dev_setup_", fileext = ".jl")
  writeLines(c(
    "using Pkg",
    "project = ARGS[1]",
    "url = ARGS[2]",
    "rev = ARGS[3]",
    "force = ARGS[4] == \"true\"",
    "Pkg.activate(project; shared=false)",
    "if force",
    "    try",
    "        Pkg.rm(\"ConScape\")",
    "    catch",
    "    end",
    "end",
    "Pkg.add(Pkg.PackageSpec(url=url, rev=rev))",
    "Pkg.add(\"ArchGDAL\")",
    "Pkg.add(\"Rasters\")",
    "Pkg.instantiate()",
    "Pkg.precompile()",
    "using ConScape",
    "required = [:Problem, :WindowedProblem, :BatchProblem, :solve, :assess]",
    "missing = [String(s) for s in required if !isdefined(ConScape, s)]",
    "isempty(missing) || error(\"Installed ConScape is missing dev API symbols: \" * join(missing, \", \"))",
    "using ArchGDAL",
    "using Rasters",
    "println(\"ConScape dev backend project: \" * project)"
  ), setup_script, useBytes = TRUE)
  on.exit(unlink(setup_script, force = TRUE), add = TRUE)

  out <- run_julia_command(
    julia,
    args = c("--startup-file=no", setup_script, project, url, rev,
             if (isTRUE(force)) "true" else "false"),
    stdout = TRUE,
    stderr = TRUE
  )
  status <- attr(out, "status")
  if (!is.null(status) && !identical(status, 0L)) {
    stop(
      "Failed to prepare the ConScape development Julia project:\n",
      paste(out, collapse = "\n"),
      call. = FALSE
    )
  }
  if (isFALSE(quiet)) {
    message(paste(out, collapse = "\n"))
  }
  project
}

#' @rdname conscape-julia
#' @export
conscape_sensitivity_setup <- function(jl_home,
                                       rev = "sensitivity",
                                       url = "https://github.com/ConScape/ConScape.jl",
                                       force = FALSE,
                                       quiet = FALSE) {
  if (!is.character(jl_home) || length(jl_home) != 1L || is.na(jl_home) ||
      !nzchar(jl_home)) {
    stop("jl_home must be a single non-empty character string.", call. = FALSE)
  }
  if (!is.character(rev) || length(rev) != 1L || is.na(rev) || !nzchar(rev)) {
    stop("rev must be a single non-empty character string.", call. = FALSE)
  }
  if (!is.character(url) || length(url) != 1L || is.na(url) || !nzchar(url)) {
    stop("url must be a single non-empty character string.", call. = FALSE)
  }
  if (!is.logical(force) || length(force) != 1L || is.na(force)) {
    stop("force must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(quiet) || length(quiet) != 1L || is.na(quiet)) {
    stop("quiet must be TRUE or FALSE.", call. = FALSE)
  }

  julia <- conscape_julia_exe(jl_home)
  if (is.na(julia) || !nzchar(julia)) {
    stop("Check that the path to the Julia binary directory is correct", call. = FALSE)
  }

  # Install into the DEFAULT Julia environment (no Pkg.activate) so the
  # stable run_conscape() path, which does `using ConScape`, picks it up.
  # Shelling out to a fresh Julia process avoids mutating any live
  # JuliaConnectoR session's package state mid-run.
  setup_script <- tempfile("conscape_sensitivity_setup_", fileext = ".jl")
  writeLines(c(
    "using Pkg",
    "url = ARGS[1]",
    "rev = ARGS[2]",
    "force = ARGS[3] == \"true\"",
    "if force",
    "    try",
    "        Pkg.rm(\"ConScape\")",
    "    catch",
    "    end",
    "end",
    "Pkg.add(Pkg.PackageSpec(url=url, rev=rev))",
    "Pkg.precompile()",
    "using ConScape",
    "required = [:sensitivity, :sensitivity_simulation]",
    "missing = [String(s) for s in required if !isdefined(ConScape, s)]",
    "isempty(missing) || error(\"Installed ConScape is missing sensitivity API symbols: \" * join(missing, \", \"))",
    "println(\"ConScape sensitivity version: \" * string(pkgversion(ConScape)))"
  ), setup_script, useBytes = TRUE)
  on.exit(unlink(setup_script, force = TRUE), add = TRUE)

  out <- run_julia_command(
    julia,
    args = c("--startup-file=no", setup_script, url, rev,
             if (isTRUE(force)) "true" else "false"),
    stdout = TRUE,
    stderr = TRUE
  )
  status <- attr(out, "status")
  if (!is.null(status) && !identical(status, 0L)) {
    stop(
      "Failed to install the ConScape sensitivity build:\n",
      paste(out, collapse = "\n"),
      call. = FALSE
    )
  }
  if (isFALSE(quiet)) {
    message(paste(out, collapse = "\n"))
  }

  version_line <- grep("^ConScape sensitivity version: ", out, value = TRUE)
  version <- if (length(version_line)) {
    sub("^ConScape sensitivity version: ", "", version_line[[1]])
  } else {
    NA_character_
  }
  invisible(version)
}

julia_warn_or_error_expr <- function(expr) {
  paste0(
    "begin\n",
    "  using Logging\n",
    "  Logging.with_logger(Logging.ConsoleLogger(stderr, Logging.Warn)) do\n",
    expr,
    "\n  end\n",
    "end"
  )
}

juliaLet_warn_or_error <- function(expr, ...) {
  juliaLet(julia_warn_or_error_expr(expr), ...)
}

#' Launch the Julia installation from R and load the `ConScape` library in Julia
#'
#' This function starts a Julia session from R and imports the `ConScape` library
#' to be used from R. It assumes that Julia is already installed in the system
#' and the path to its executables is given as the `julia_path` argument.
#' Set `install_libraries = TRUE` explicitly to install or update `ConScape`.
#' The default verifies that the required Julia libraries are present and stops
#' without changing the Julia environment when they are missing.
#'
#' @param julia_path `[character]` \cr The directory for the Julia bin, e.g.
#' "C:/Programs/Julia-1.9.3/bin".
#' @param install_libraries `[logical]` \cr If `FALSE` (default), Julia will be
#' launched and the required libraries will be loaded without installing them.
#' If `TRUE`, the libraries will be (re-)installed in Julia.
#'
#' @return NULL.
#' @keywords internal
#' @noRd
#' @importFrom JuliaConnectoR juliaLet
#'
ConScapeR_setup <- function(julia_path, install_libraries = FALSE) {
  old_bindir <- Sys.getenv("JULIA_BINDIR", unset = NA_character_)
  on.exit(restore_conscape_envvar("JULIA_BINDIR", old_bindir), add = TRUE)
  Sys.setenv(JULIA_BINDIR = julia_path)

  required_pkgs <- c("ConScape", "SparseArrays", "Statistics")

  if (isTRUE(install_libraries)) {
    juliaEval("using Pkg; Pkg.add(\"ConScape\")")
  }
  check_julia_pkgs(required_pkgs)

  # Calls below use qualified Julia names. Building R proxy objects for every
  # module member is unnecessary and leaves finalizers across session restarts.
  invisible(juliaEval("using ConScape, SparseArrays, Statistics, Logging; nothing"))
}

#' Wrapper for the Grid function of `ConScape`
#'
#' Creates a Grid from affinities, sources, targets and costs.
#' Affinities, sources and targets can be provided either as
#' `SpatRaster` from the `terra` library or as `matrix`.
#' The costs can be provided as `SpatRaster` or `matrix`,
#' but also as a string describing a transformation from the affinity matrix
#' (e.g. `"x -> -log(x)"`).
#'
#' @param affinities `[SpatRaster, matrix]` \cr The affinities, represent the likelihood
#' of movement. They can be provided as a `SpatRaster` representing the affinity,
#' permeability, or resistance of each pixel to movement (in which case it is
#' internally transformed into a matrix), or as a matrix with affinities between
#' pairs of sources-targets directly.
#' @param sources `[SpatRaster, matrix]` \cr Map or matrix presenting the habitat
#' suitability/quality of source cells.
#' @param targets `[SpatRaster, matrix]` \cr Map or matrix presenting the habitat
#' suitability/quality of target cells.
#' @param costs `[SpatRaster, matrix, character]` \cr Map or matrix presenting the
#' cost of movement through each cell. Alternatively, a string describing a transformation
#' from the affinity matrix (e.g. `"x -> -log(x)"`)
#'
#' @return A `ConScape.Grid` object within Julia.
#' @keywords internal
#' @noRd
Grid <- function(affinities, sources, targets, costs) {
  # affinities
  if (inherits(affinities, "SpatRaster")) {
    affinities <- terra::as.matrix(affinities, wide = T)
  }
  # sources
  if (inherits(sources, "SpatRaster")) {
    sources <- terra::as.matrix(sources, wide = T)
  }
  # targets
  if (inherits(targets, "SpatRaster")) {
    targets <- terra::as.matrix(targets, wide = T)
  }
  # costs
  if (inherits(costs, "SpatRaster")) {
    costs <- terra::as.matrix(costs, wide = T)
  }

  # check NaNs
  if (inherits(costs, "matrix")) {
    nans <- is.nan(sources) | is.nan(targets) | is.nan(affinities) | is.nan(costs)
    costs[nans] <- NaN
  } else {
    nans <- is.nan(sources) | is.nan(targets) | is.nan(affinities)
  }
  sources[nans] <- NaN
  targets[nans] <- NaN
  affinities[nans] <- NaN

  # create Grid
  if (inherits(costs, "character")){
    cost_expr <- conscape_cost_function_julia(
      costs,
      "ConScape.graph_matrix_from_raster(affinities)"
    )
    g <- juliaLet_warn_or_error(
      paste0("ConScape.Grid(size(affinities)...,
              affinities=ConScape.graph_matrix_from_raster(affinities),
              source_qualities=sources,
              target_qualities=SparseArrays.sparse(targets),
              costs=", cost_expr, ")"),
      affinities=affinities, sources=sources, targets=targets)
  } else {
    g <- juliaLet_warn_or_error("ConScape.Grid(size(affinities)...,
                  affinities=ConScape.graph_matrix_from_raster(affinities),
                  source_qualities=sources,
                  target_qualities=SparseArrays.sparse(targets),
                  costs=ConScape.graph_matrix_from_raster(costs))",
                                  affinities=affinities, sources=sources, targets=targets, costs=costs)
  }
  return(g)
}


#' Convert a matrix to raster
#'
#' @param mat `[matrix]` \cr Matrix to be converted.
#' @param rast `[SpatRaster]` \cr Template raster, usually one of those used in the
#' `ConScapeR::Grid` function.
#'
#' @return `[SpatRaster]`
#' @keywords internal
#' @noRd
#'
mat2rast <- function(mat, rast){
  rast2 <- terra::rast(mat, extent = terra::ext(rast), crs = terra::crs(rast))
  return(rast2)
}

#' Convert a node vector to matrix
#'
#' @param vec `[matrix]` \cr Matrix to be converted
#' @param g `[Grid]` \cr Template raster, usually one of those used in the
#' `ConScapeR::Grid` function.
#'
#' @return `[matrix]`
#' @keywords internal
#' @noRd
#'
vec2mat <- function(vec, g){
  mat <- juliaLet_warn_or_error("ConScape._vec_to_grid(g, vec)", g=g, vec=vec)
  return(mat)
}

#' Wrapper for the GridRSP function of `ConScape`
#'
#' Creates a GridRSP from a ConScape.Grid and the randomness parameter. Theta closer to zero gives a more random movement,
#' as theta increases the RSP distribution will converge to the optimal or least-cost paths.
#' Note that the computation becomes numerically unstable as theta becomes really small or large.
#' See Van Moorter et al. (2023, Methods in Ecology and Evolution) for more details.
#'
#' @param g `[Grid]` \cr The output from the `ConScapeR::Grid` function.
#' @param theta `[numeric]` \cr The randomness parameter theta. Lower `theta` values
#' represent a more random walk, and higher values a more least-cost path behavior.
#'
#' @return A `ConScape.GridRSP` object within Julia.
#' @keywords internal
#' @noRd
#'
GridRSP <- function(g, theta) {
  h <- juliaLet_warn_or_error("ConScape.GridRSP(g, \u03b8=theta)", g=g, theta=theta)
  return(h)
}

#' Wrapper for the `betweenness_qweighted` function of `ConScape`
#'
#' Computes the quality-weighted betweenness for a ConScape.GridRSP object.
#' See Van Moorter et al. (2023, Methods in Ecology and Evolution) for more details.
#'
#' @param h `[GridRSP]` \cr The output from the `ConScapeR::Grid` function.
#'
#' @return `matrix`
#' @keywords internal
#' @noRd
#'
betweenness_qweighted <- function(h) {
  betw <- juliaLet_warn_or_error("ConScape.betweenness_qweighted(h)", h=h)
  return(betw)
}

#' Wrapper for the `betweenness_kweighted` function of `ConScape`
#'
#' Computes the quality- and proximity-weighted betweenness for a ConScape.GridRSP object.
#' See Van Moorter et al. (2023, Methods in Ecology and Evolution) for more details.
#'
#' @param h `[GridRSP]` \cr The output from the `ConScapeR::Grid` function.
#' @param alpha `[numeric]` \cr The distance scaling for the exponential distance
#' to proximity transformation.
#'
#' @return `matrix`
#' @keywords internal
#' @noRd
#'
betweenness_kweighted <- function(h, alpha) {
  betw <- juliaLet_warn_or_error("ConScape.betweenness_kweighted(h, distance_transformation=x -> exp(-x*alpha))", h=h, alpha=alpha)
  return(betw)
}

coarse_grid <- function(g, land_mark){
  coarse <- juliaLet_warn_or_error("ConScape.coarse_graining(g, land_mark)",
                      g=g, land_mark = land_mark)
  return(coarse)
}

#' Wrapper for the `connected_habitat` function of `ConScape`
#'
#' Computes the habitat functionality for a ConScape.GridRSP object.
#' See Van Moorter et al. (2023, Methods in Ecology and Evolution) for more details.
#'
#' @param h `[GridRSP]` \cr The output from the `ConScapeR::Grid` function.
#' @param alpha `[numeric]` \cr The distance scaling for the exponential distance to
#' proximity transformation.
#'
#' @return A `matrix` with loca (pixel) measures of habitat functionality.
#' @keywords internal
#' @noRd
#'
connected_habitat <- function(h, alpha) {
  func <- juliaLet_warn_or_error("ConScape.connected_habitat(h, distance_transformation=x -> exp(-x*alpha))", h=h, alpha=alpha)
  return(func)
}

#' Wrapper for the `expected_cost` function of `ConScape`
#'
#' Computes the RSP expected cost between all sources and non-zero targets.
#' See Van Moorter et al. (2023, Methods in Ecology and Evolution) for more details.
#'
#' @param h `[GridRSP]` \cr The output from the `ConScapeR::Grid` function.
#'
#' @keywords internal
#' @noRd
#'
expected_cost <- function(h) {
  dists = juliaLet_warn_or_error("ConScape.expected_cost(h)", h=h)
  return(dists)
}

sensitivity <- function(h,
                        wrt = "Q",
                        alpha = 1,
                        landscape_measure = "sum",
                        unitless = TRUE,
                        method = "analytical",
                        diagvalue = NULL,
                        target_equal_source = TRUE,
                        one_out_of = 1L) {
  fun <- if (identical(method, "simulation")) {
    "sensitivity_simulation"
  } else {
    "sensitivity"
  }
  extra <- if (identical(method, "simulation")) {
    ", one_out_of=one_out_of"
  } else {
    ""
  }
  juliaLet_warn_or_error(
    paste0(
      "ConScape.", fun,
      "(h, distance_transformation=ConScape.ExpMinus(), \u03b1=alpha, ",
      "wrt=wrt, landscape_measure=landscape_measure, unitless=unitless, ",
      "diagvalue=diagvalue, target_equal_source=target_equal_source", extra, ")"
    ),
    h = h,
    wrt = wrt,
    alpha = alpha,
    landscape_measure = landscape_measure,
    unitless = unitless,
    diagvalue = diagvalue,
    target_equal_source = target_equal_source,
    one_out_of = as.integer(one_out_of)
  )
}





# Verify required Julia packages without modifying the Julia environment.
check_julia_pkgs <- function(pkgs) {
  # Preserve Julia's diagnostic for missing artifacts or incompatible
  # libraries. Reinstalling ConScape alone may not resolve a load failure.
  checks <- lapply(pkgs, function(pkg) {
    juliaEval(paste0(
      'try ',
      '    using ', pkg, '; ',
      '    true ',
      'catch e ',
      '    sprint(showerror, e) ',
      'end'
    ))
  })

  available <- vapply(checks, isTRUE, logical(1))
  missing <- pkgs[!available]
  if (length(missing)) {
    details <- Filter(is.character, checks[!available])
    stop(
      "Required Julia package", if (length(missing) == 1L) " is" else "s are",
      " not installed or could not load: ", paste(missing, collapse = ", "), ". ",
      "Install ConScape explicitly with ",
      "conscape_julia_start(jl_home, install_libraries = TRUE), then retry.",
      if (length(details)) paste0("\n", paste(unlist(details), collapse = "\n")),
      call. = FALSE
    )
  }
  invisible(TRUE)
}
