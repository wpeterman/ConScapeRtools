# ConScapeRtools

README last updated: 2026-12-24

| CI | License |
|----|----|
| [![R-CMD-check](https://github.com/wpeterman/ConScapeRtools/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/wpeterman/ConScapeRtools/actions/workflows/R-CMD-check.yaml) | [![License: GPL v2](https://img.shields.io/badge/License-GPL_v2-blue.svg)](https://www.gnu.org/licenses/old-licenses/gpl-2.0.html) |

## Overview

ConScape is a Julia library that measures how well a landscape connects
habitat for a moving organism. It weights every pair of raster cells by
their habitat quality and by how easily an animal can travel between them,
using the randomized shortest-path movement model, which spans the range
from a random walk to strict least-cost movement. The work grows quickly
with the number of cells, so a single ConScape graph soon becomes too large
for one computer.

ConScapeRtools runs ConScape from R and makes large landscapes tractable. It
splits a landscape into overlapping tiles, runs ConScape on each tile, and
reassembles the tile outputs into continuous maps of connected habitat and
betweenness. It also:

- converts a maximum movement distance into ConScape's distance-decay
  scale and suggests tile widths;
- compares the memory and work of alternative tile designs before a run;
- checks tiled results against an untiled run of the same area;
- runs tiles in parallel with Julia threads, Julia processes, or R
  sessions; and
- maps sensitivity, elasticity, and criticality, which show where a change
  in habitat quality or permeability would matter most for connectivity.

## Installation

ConScapeRtools has two parts: the R package, which prepares tiles and
reassembles maps, and the Julia library ConScape, which does the numerical
work.

Install the R package from GitHub:

``` r
# Install 'remotes' package, if needed
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes", repos = "https://cloud.r-project.org")
}

remotes::install_github("wpeterman/ConScapeRtools",
                        build_vignettes = TRUE) # Install & build vignettes
```

Building the vignettes does not need Julia. Then install Julia 1.10 or later
from <https://julialang.org/downloads/>, and install ConScape from a Julia
session:

``` julia
using Pkg
Pkg.add("ConScape")
```

ConScapeRtools needs the folder that holds the Julia executable. Run
`Sys.BINDIR` in Julia to print it, and check the connection from R:

``` r
library(ConScapeRtools)
jl_home <- "C:/path/to/julia/bin"   # the folder printed by Sys.BINDIR

conscape_julia_start(jl_home)
conscape_julia_status()   # TRUE while the session is open
conscape_julia_stop()
```

## A first example

The package includes a habitat suitability raster and an affinity
(permeability) raster. This example calibrates the movement model, writes
the tiles, runs ConScape, and maps the results:

``` r
library(ConScapeRtools)
library(terra)

habitat  <- rast(system.file("extdata", "suitability.asc", package = "ConScapeRtools"))
affinity <- rast(system.file("extdata", "affinity.asc", package = "ConScapeRtools"))

# 1. Turn a 1,200 m movement distance into a decay scale and tile widths
td <- tile_design(r_mov = affinity, r_target = habitat, max_d = 1200,
                  theta = 0.1, trim_threshold = 0.05, landmark = 5L,
                  jl_home = jl_home)

# 2. Write matched tiles and a habitat mask
prep <- conscape_prep(tile_d = td$tile_d, tile_trim = td$tile_trim,
                      landmark = td$landmark, asc_dir = "conscape_tiles",
                      r_target = habitat, r_src = habitat, r_mov = affinity,
                      clear_dir = TRUE)

# 3. Run ConScape on every tile and reassemble the maps
cs <- run_conscape(conscape_prep = prep, out_dir = "conscape_run",
                   theta = td$theta, distance_scale = td$distance_scale,
                   jl_home = jl_home)

summary(cs)   # one row per output layer
plot(cs)      # connected habitat (fcon) and betweenness (btwn)
```

`fcon` shows how much high-quality habitat each cell is effectively
connected to, and `btwn` shows how strongly each cell carries movement
between habitat. Keep the tile folder, the run folder, and folders of files
you want to keep apart, because `conscape_prep()` and `run_conscape()` can
clear their folders.

## Learn more

The vignettes work through the example rasters and explain how to read each
result. Start with the first one, then turn to the topic you need. Open one
in R with `vignette("v01-getting-started", package = "ConScapeRtools")`.

| Vignette | Name in `vignette()` |
|:---|:---|
| 01. Getting started with ConScapeRtools | `v01-getting-started` |
| 02. Design tiles and choose parameters | `v02-tile-design` |
| 03. Validate tiled results and scale up | `v03-validation-performance` |
| 04. Map sensitivity and criticality | `v04-sensitivity` |

Reference topics in the help system give the details that the vignettes
leave out:

| Help topic | What it covers |
|:---|:---|
| `?ConScapeRtools` | Package overview and the workflow, step by step |
| `?"ConScapeRtools-glossary"` | Plain-language definitions of the terms used |
| `?run_conscape` | Input forms, reassembly, parallel options, and checks |
| `?conscape_api_slots` | How the R arguments map to ConScape |

`NEWS` lists the changes in each version.

## Experimental and optional components

- Sensitivity and elasticity maps need a ConScape build from the
  `sensitivity` branch, which is not part of the registered ConScape
  release. Install it with `conscape_sensitivity_setup()`.
- `run_conscape(backend = "conscape_dev")`, a bridge to ConScape's
  development `WindowedProblem` and `BatchProblem` objects, is disabled in
  this release because the audited upstream revision fails. Its arguments
  are kept for a future repair.

## Citation

Run `citation("ConScapeRtools")` to cite the package version you used, and
cite the ConScape library:

Van Moorter, B., I. Kivimäki, A. Noack, R. Devooght, M. Panzacchi, K. R.
Hall, P. Leleux, and M. Saerens. 2023. Accelerating advances in landscape
connectivity modelling with the ConScape library. Methods in Ecology and
Evolution 14:133–145. <https://doi.org/10.1111/2041-210X.13850>

## License

ConScapeRtools is released under the GNU General Public License version 2.
Some Julia helpers adapt numerical routines from
[ConScape.jl](https://github.com/ConScape/ConScape.jl), also under GPL-2.
The installed `COPYRIGHTS` file lists the source versions and changes.
