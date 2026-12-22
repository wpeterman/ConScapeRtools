# From the checkout, pass an extracted copy of 008f903 as the first argument.
using ConScape, Random, LinearAlgebra, SparseArrays, Logging
module Before
include(joinpath(abspath(ARGS[1]), "inst", "extdata", "conscape.jl"))
end
include(joinpath(@__DIR__, "..", "inst", "extdata", "conscape.jl"))
BLAS.set_num_threads(1)

function compare(label, before, after)
    ref, check = before(), after()  # warm compilation outside timed runs
    @assert length(ref) == length(check)
    for (x, y) in zip(ref, check)
        @assert size(x) == size(y) && all(isfinite, x) && all(isfinite, y)
        @assert isapprox(x, y; rtol=1e-10, atol=1e-10)
    end
    err = maximum(maximum(abs.(x .- y)) for (x, y) in zip(ref, check))
    for trial in 1:3
        for version in (isodd(trial) ? ("before", "after") : ("after", "before"))
            f = version == "before" ? before : after
            GC.gc()
            run = @timed f()
            println(join((label, version, trial, run.time, run.bytes / 1e6, err), ','))
            flush(stdout)
        end
    end
end

function benchmark(n, density)
    rng = MersenneTwister(2718)
    movement = 0.2 .+ 0.6 .* rand(rng, n, n)
    source, target = rand(rng, n, n), rand(rng, n, n)
    target[rand(rng, n, n) .> density] .= 0
    A = ConScape.graph_matrix_from_raster(movement)
    grid(t) = ConScape.Grid(n, n; affinities=A, source_qualities=source, target_qualities=t)
    g = grid(sparse(target))
    decay(x) = exp(-x / 10)
    label = "$(n)x$(n)_$(nnz(g.target_qualities))"
    if n == 160
        compare("landmark4_$label",
                () -> (grid(ConScape.coarse_graining(g, 4)).target_qualities,),
                () -> (_with_targets(g, _coarse_targets(g, 4)).target_qualities,))
        return
    end
    compare("default_$label",
            () -> Before._streamed_default_surfaces(g, 0.1, decay),
            () -> _streamed_default_surfaces(g, 0.1, decay))
    if density == 1
        compare("free_energy_$label",
                () -> Before._paired_metric_surfaces(ConScape.GridRSP(g; θ=0.1),
                                                      ConScape.free_energy_distance, decay),
                () -> _streamed_surfaces(g, 0.1, decay; connectivity=ConScape.free_energy_distance)[1:2])
        compare("qweighted_$label",
                () -> (ConScape.betweenness_qweighted(ConScape.GridRSP(g; θ=0.1)),),
                () -> (_streamed_surfaces(g, 0.1, decay; connected=false, between=false, quality=true)[3],))
    end
end

println("case,version,trial,seconds,allocated_MB,max_absolute_difference")
with_logger(ConsoleLogger(stderr, Logging.Warn)) do
    benchmark(40, 1.0)
    benchmark(80, 0.05)
    benchmark(160, 1.0)
end
