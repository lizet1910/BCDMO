# Utilities shared by the runner and the analyses: starting points, statistics, CSV files and
# provenance of the runs.

using BCDMO, DelimitedFiles, Downloads, LinearAlgebra, Printf, Random, SparseArrays

const EXPERIMENTS = @__DIR__
const ROOT = dirname(EXPERIMENTS)
const DATA = joinpath(ROOT, "data")                  # SuiteSparse matrices (downloaded, not versioned)
const RESULTS = joinpath(EXPERIMENTS, "results")     # one folder per task file
const TABLES = joinpath(EXPERIMENTS, "tables")       # LaTeX table bodies and figures

"""
    starting_points(n, N, scale; seed=3)

The first `N` starting points `x0_k = scale .* randn(rng, n)`, `rng = MersenneTwister(seed)`, drawn in
sequence (as `multistart`): the k-th point does not depend on `N`. With scaled blocks, `scale = 1 ./ scales`.
"""
starting_points(n, N, scale; seed=3) = (rng = MersenneTwister(seed); [scale .* randn(rng, n) for _ in 1:N])

"Median; mean of the two central values when the length is even."
median_(v) = (s = sort(v); m = length(s); isodd(m) ? s[(m + 1) ÷ 2] : (s[m ÷ 2] + s[m ÷ 2 + 1]) / 2)

"Quantile with linear interpolation, h = (N − 1)t + 1 (type 7)."
function quantile_(v, t)
    s = sort(v); N = length(s); h = (N - 1) * t + 1
    lo = floor(Int, h); hi = min(lo + 1, N)
    return s[lo] + (h - lo) * (s[hi] - s[lo])
end

"Provenance of a run: commit of BCDMO (with +mod if tracked files outside experiments/results changed), Julia, BLAS threads, host, CPU, date."
function provenance()
    commit = try readchomp(`git -C $ROOT rev-parse --short HEAD`) catch; "?" end
    dirty = try !isempty(readchomp(`git -C $ROOT status --porcelain --untracked-files=no -- . ':(exclude)experiments/results'`)) catch; false end
    cpu = isempty(Sys.cpu_info()) ? "?" : strip(Sys.cpu_info()[1].model)
    return "commit=$(commit)$(dirty ? "+mod" : "");julia=$(VERSION);blas_threads=$(BLAS.get_num_threads());" *
           "host=$(gethostname());cpu=$(cpu);" *
           "date=$(Libc.strftime("%Y-%m-%dT%H:%M:%S", time()))"
end

"Read a CSV file with a header line; return a vector of Dict(column => value) (numbers parsed)."
function read_rows(file)
    d, h = readdlm(file, ','; header=true, quotes=true)
    names = strip.(string.(vec(h)))
    return [Dict{String,Any}(names[k] => d[l, k] for k in eachindex(names)) for l in 1:size(d, 1)]
end

"Rows of all worker files `results/<task>/w*.csv`."
function task_rows(task)
    dir = joinpath(RESULTS, task)
    files = isdir(dir) ? filter(f -> startswith(f, "w") && endswith(f, ".csv"), readdir(dir)) : String[]
    return reduce(vcat, [read_rows(joinpath(dir, f)) for f in files]; init=Dict{String,Any}[])
end

function write_csv(file, header, rows)
    mkpath(dirname(file))
    open(file, "w") do io
        println(io, join(header, ','))
        for r in rows
            println(io, join((x isa AbstractString ? replace(x, ',' => ';') : string(x) for x in r), ','))
        end
    end
end

"Protocol of the task files (methods.jl): environment variable BCDMO_PROTOCOL, default current."
default_protocol() = Symbol(get(ENV, "BCDMO_PROTOCOL", "current"))

"""
    mktask(prefix, instance, k, method; protocol, ε=1e-2, stationarity_norm=:max, maxiter, max_fevals,
           time_limit=Inf, reps=1)

A task of the runner; the id is "<prefix>|<method>|k=<k>|<protocol>" (ε and the norm are added when
they differ from 1e-2 and :max).
"""
function mktask(prefix, inst, k, method; protocol=default_protocol(), ε=1e-2, stationarity_norm=:max,
                maxiter, max_fevals, time_limit=Inf, reps=1)
    extra = (ε == 1e-2 ? "" : "|eps=$ε") * (stationarity_norm === :max ? "" : "|$stationarity_norm")
    return (id="$prefix|$method$extra|k=$k|$protocol", instance=inst, k=k, method=method, protocol=protocol,
            ε=ε, stationarity_norm=stationarity_norm, maxiter=maxiter, max_fevals=max_fevals,
            time_limit=time_limit, reps=reps)
end
