# ---------------------------------------------------------------------------
# Pareto front: multiple starting points, nondominated filter,
# summary and saving of the statistics
# ---------------------------------------------------------------------------

_dominates(u, v) = all(u .<= v) && any(u .< v)

"Indices of the nondominated columns of F (r × N)."
function nondominated(F::AbstractMatrix)
    N = size(F, 2)
    keep = trues(N)
    for a in 1:N
        for b in 1:N
            if b != a && _dominates(view(F, :, b), view(F, :, a))
                keep[a] = false
                break
            end
        end
    end
    return findall(keep)
end

"""
    multistart(P, blocks, N; opts = BCDOptions(), scale = 1.0, seed = 1, show_progress = true,
               method = :bcdmo, points = nothing)

Run Algorithm 1 (method = :bcdmo; any value other than :fs and :fsbb also runs it) or the steepest
descent of Fliege and Svaiter (method = :fs, or :fsbb with the Barzilai–Borwein step and nonmonotone line
search; ε, maxiter, max_fevals, time_limit and stationarity_norm come from `opts`, `c_armijo` keeps its
default; :fsbb uses memory = 10) from N starting points x0 = scale .* randn(n) (`scale` a number or a
vector of length n; generator seeded with `seed`), or from the columns of `points` (n × N), if given;
the starting points do not depend on the method. `show_progress` prints one line per run.
Return (X, F, stats_list), with X (n × N) and F (r × N).
"""
function multistart(P::AbstractMOProblem, blocks, N::Int;
                           opts::BCDOptions=BCDOptions(), scale=1.0, seed::Int=1,
                           show_progress::Bool=true, method::Symbol=:bcdmo,
                           points::Union{Nothing,AbstractMatrix}=nothing)
    rng = MersenneTwister(seed)
    n = nvariables(P); r = nobjectives(P)
    points === nothing || @assert size(points) == (n, N)
    X = zeros(n, N); F = zeros(r, N)
    stats_list = BCDStats[]
    for k in 1:N
        x0 = points === nothing ? scale .* randn(rng, n) : Vector{Float64}(points[:, k])
        if method == :fs
            x, Fx, stats = steepest_descent(P, x0; ε=opts.ε, maxiter=opts.maxiter, max_fevals=opts.max_fevals, time_limit=opts.time_limit,
                                    stationarity_norm=opts.stationarity_norm)
        elseif method == :fsbb
            x, Fx, stats = steepest_descent(P, x0; ε=opts.ε, maxiter=opts.maxiter, max_fevals=opts.max_fevals,
                                    bb_step=true, memory=10, time_limit=opts.time_limit, stationarity_norm=opts.stationarity_norm)
        else
            x, Fx, stats = bcdmo(P, x0, blocks; opts=opts)
        end
        X[:, k] = x; F[:, k] = Fx
        push!(stats_list, stats)
        show_progress && @printf("run %4d/%d  %-10s iter = %6d  block0 = %5d  time = %.2fs\n",
                           k, N, string(stats.status), stats.iter, stats.block0_steps, stats.elapsed)
    end
    return X, F, stats_list
end

_median(v) = (s = sort(v); m = length(s); isodd(m) ? s[(m + 1) ÷ 2] : (s[m ÷ 2] + s[m ÷ 2 + 1]) / 2)

"Print the number of converged runs, the medians of the statistics of several runs and the fraction of steps in block 0."
function summarize(stats_list::Vector{BCDStats})
    conv = count(e -> e.status == :converged, stats_list)
    @printf("converged: %d of %d\n", conv, length(stats_list))
    for (name, f) in (("outer iterations", e -> e.iter), ("evaluations of F", e -> e.fevals),
                      ("computations of G_j", e -> e.block_measure_evals), ("computations of G_0", e -> e.full_measure_evals), ("equivalent gradients", e -> e.grad_evals),
                      ("steps in block 0", e -> e.block0_steps), ("time (s)", e -> e.elapsed))
        @printf("  median of %-20s %12.4g\n", name * ":", _median(Float64.(map(f, stats_list))))
    end
    frac = sum(e.block0_steps for e in stats_list) / max(1, sum(e.iter for e in stats_list))
    @printf("  fraction of steps in block 0: %.4f\n", frac)
end

"""
    save_stats(file, stats_list, F)

Write the statistics to a CSV file, one row per run, with `F` (r × N) the final values of the runs. Columns:
`execucao` (run index), `status`, `iter`, `avalF` (`fevals`), `avalGj` (`block_measure_evals`), `avalG0`
(`full_measure_evals`), `passos_bloco0` (`block0_steps`), `duplicacoes` (`doublings`), `grad_equiv`
(`grad_evals`), `sigma_final`, `G_final`, `residuo_max`, `tempo` (`elapsed`) and `f1`, …, `fr`. The other fields
of [`BCDStats`](@ref) are not written.
"""
function save_stats(file::AbstractString, stats_list::Vector{BCDStats}, F::AbstractMatrix)
    r = size(F, 1)
    col_names = ["execucao" "status" "iter" "avalF" "avalGj" "avalG0" "passos_bloco0" "duplicacoes" "grad_equiv" "sigma_final" "G_final" "residuo_max" "tempo" ["f$i" for i in 1:r]...]
    rows = [Any[k, string(e.status), e.iter, e.fevals, e.block_measure_evals, e.full_measure_evals, e.block0_steps,
                  e.doublings, e.grad_evals, e.σfinal, e.Gfinal, e.max_residual, e.elapsed, F[:, k]...]
              for (k, e) in enumerate(stats_list)]
    open(file, "w") do io
        writedlm(io, col_names, ',')
        for l in rows
            writedlm(io, permutedims(l), ',')
        end
    end
end
