# Run the tasks of one experiment (one CSV line per run).
#
#   julia --project=experiments experiments/runner.jl <task> [worker nworkers]
#
# <task>: a file experiments/tasks/<task>.jl defining `tasks()`, a vector of NamedTuples with fields
#   id, instance (see instances.jl), k (starting point), method (see methods.jl), protocol, ε,
#   stationarity_norm, maxiter, max_fevals, time_limit, reps.
# Worker w of nworkers runs the tasks at positions i with mod1(i, nworkers) == w and writes
# experiments/results/<task>/w<w>_<protocol>.csv (w<w>.csv if the tasks mix protocols). Resumable: tasks whose id is
# already in the file are skipped.
# The time is the minimum over `reps` repetitions; the other columns come from the first one. BLAS runs in one
# thread, so that every method is timed in one thread.

include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "instances.jl"))
include(joinpath(@__DIR__, "methods.jl"))

const HEADER = ["id", "task", "instance", "k", "method", "protocol", "eps", "stationarity_norm",
                string.(RUN_FIELDS)..., "F", "elapsed", "reps", "provenance"]

function main(args)
    task = args[1]
    worker = length(args) >= 2 ? parse(Int, args[2]) : 1
    nworkers = length(args) >= 3 ? parse(Int, args[3]) : 1
    include(joinpath(EXPERIMENTS, "tasks", task * ".jl"))
    list = Base.invokelatest(tasks)

    dir = joinpath(RESULTS, task); mkpath(dir)
    protocols = unique(t.protocol for t in list)
    file = joinpath(dir, length(protocols) == 1 ? "w$(worker)_$(protocols[1]).csv" : "w$(worker).csv")
    done = Set{String}()
    if isfile(file)
        for (i, l) in enumerate(eachline(file))
            i > 1 && push!(done, split(l, ',')[1])
        end
    else
        open(io -> println(io, join(HEADER, ',')), file, "w")
    end
    mine = [t for (i, t) in enumerate(list) if mod1(i, nworkers) == worker && !(t.id in done)]
    BLAS.set_num_threads(1)     # times in one thread, also in dense linear algebra (Cholesky of second-order models)
    prov = provenance()
    println("worker $worker/$nworkers: $(length(mine)) pending tasks out of $(length(list)); $prov")

    warm_up()
    for t in mine
        P, blocks, x0 = instance(t.instance, t.k)
        st, F, tmin = run_method(t.method, P, blocks, x0; protocol=t.protocol, ε=t.ε, stationarity_norm=t.stationarity_norm,
                                 maxiter=t.maxiter, max_fevals=t.max_fevals, time_limit=t.time_limit, reps=t.reps)
        row = Any[t.id, task, label(t.instance), t.k, t.method, t.protocol, t.ε, t.stationarity_norm,
                  (getfield(st, f) for f in RUN_FIELDS)..., join(F, ' '), tmin, t.reps, prov]
        open(io -> println(io, join((x isa AbstractString ? replace(x, ',' => ';') : string(x) for x in row), ',')), file, "a")
        @printf("%-60s %-12s %-10s grad %10.1f  time %8.3f\n", t.id, t.method, st.status, st.grad_evals, tmin)
        flush(stdout)
    end
    println("worker $worker finished")
end

main(ARGS)
