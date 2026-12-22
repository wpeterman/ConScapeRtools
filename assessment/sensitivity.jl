# Use the sensitivity branch in a separate project. Compare upstream analytical
# derivatives with upstream finite differences on the same small graph.
using ConScape, SparseArrays, LinearAlgebra, Random, Logging
BLAS.set_num_threads(1)
function audit()
    Random.seed!(2718)
    rng = MersenneTwister(2718)
    mov = 0.2 .+ 0.5 .* rand(rng, 3, 4)
    q = 0.3 .+ 0.6 .* rand(rng, 3, 4)
    println("connectivity,theta,cost,measure,diagvalue,wrt,relative_max_error,maximum_change_in_Z")
    for (conn, theta, cost, measure, diag) in (
            (ConScape.expected_cost, 0.1, ConScape.MinusLog(), "sum", nothing),
            (ConScape.free_energy_distance, 0.1, ConScape.MinusLog(), "sum", nothing),
            (ConScape.power_mean_proximity, 0.1, ConScape.MinusLog(), "sum", nothing),
            (ConScape.survival_probability, 1.0, ConScape.MinusLog(), "sum", nothing),
            (ConScape.least_cost_distance, 0.1, ConScape.MinusLog(), "sum", nothing),
            (ConScape.power_mean_proximity, 1.0, ConScape.MinusLog(), "sum", nothing),
            (ConScape.expected_cost, 0.1, ConScape.Inv(), "sum", nothing),
            (ConScape.expected_cost, 0.1, ConScape.MinusLog(), "sum", 0.0),
            (ConScape.expected_cost, 0.1, ConScape.MinusLog(), "eigenanalysis", nothing))
        grid = ConScape.Grid(size(mov)...; affinities=ConScape.graph_matrix_from_raster(mov),
                             costs=cost, source_qualities=q, target_qualities=sparse(q))
        for wrt in ("Q", "A", "C", "A&C=f(A)", "C&A=f(C)")
            # Always start with independent fundamental matrices so mutating
            # one calculation cannot affect another calculation's reference.
            h = ConScape.GridRSP(grid; θ=theta)
            settings = (; connectivity_function=conn, α=1/3, wrt=wrt,
                        landscape_measure=measure, diagvalue=diag, unitless=false)
            before = copy(h.Z)
            analytical = ConScape.sensitivity(h; settings...)
            simulation = ConScape.sensitivity_simulation(ConScape.GridRSP(grid; θ=theta); settings...)
            err = maximum(abs.(analytical .- simulation))
            scale = maximum(abs, simulation)
            relative = scale == 0 ? (err == 0 ? 0.0 : Inf) : err / scale
            println(join((nameof(conn), theta, nameof(typeof(cost)), measure, diag, wrt, relative, maximum(abs.(h.Z .- before))), ','))
            flush(stdout)
        end
    end
end
with_logger(audit, ConsoleLogger(stderr, Logging.Warn))
