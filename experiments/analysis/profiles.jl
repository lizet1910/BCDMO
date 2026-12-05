# Performance profiles (Dolan and Moré) of Sec. 5 of the manuscript (convex set: Fig. 1), from the existing runs.
#
#   julia --project=experiments experiments/analysis/profiles.jl [protocol]
#
# A problem is a pair (instance, starting point); cost = equivalent gradients or time; a run that did not
# converge has cost Inf. Two sets, each with the methods run on all of its problems:
#   convex   real matrices, construction (a) (task real, 9 × 20) and synthetic n ∈ {1000, 2000, 5000},
#            c ∈ {0, 1} (task competitors, 6 × 10): blocks (first order), block 0 only, FS, FS-BB;
#   cauchy   Cauchy loss, construction (b): real matrices (9 × 10) and synthetic n = 2000, c = 0 (5) (task
#            nonconvex): blocks (first and second order), block 0 only, FS-BB.
# Writes experiments/tables/pp_<set>_<grad|time>_<protocol>.pdf and prints, per method, the fraction of
# problems with ratio 1 (cheapest), ≤ 2, ≤ 4 and finite (solved), and the instances of the problems with ratio 1 and
# with ratio > 4; the printed numbers are also written to experiments/tables/profiles_<protocol>.txt.

include(joinpath(@__DIR__, "summaries.jl"))
using Plots

const REAL = ["ch6-6-b3", "ch7-8-b2", "mk10-b3", "Franz5", "Franz6", "Franz7", "Franz8", "Franz9", "Franz10"]
const OKABE_ITO = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#000000"]
# figures are shown two per line (half the text width): larger fonts than in supplement.jl
const STYLE = (guidefontsize=16, tickfontsize=14, legendfontsize=13, framestyle=:box, grid=false, size=(500, 420),
               left_margin=3Plots.mm, bottom_margin=3Plots.mm, right_margin=3Plots.mm)
const LABEL = Dict("blocks|linear" => "blocks, first order", "blocks|hess" => "blocks, second order",
                   "block0|linear" => "block 0 only", "fs|linear" => "Fliege–Svaiter",
                   "fsbb|linear" => "Fliege–Svaiter BB")

const REPORT = IOBuffer()
say(args...) = (println(REPORT, args...); println(args...))

converged_cost(r, f) = string(r["status"]) == "converged" ? Float64(r[f]) : Inf

"Cost matrix (problems × methods); `groups[i]` = (problem prefix, Dict(method => group key))."
function cost_matrix(S, groups, methods, field)
    problems = Tuple{String,Int}[]; T = Vector{Vector{Float64}}()
    for (pname, keys) in groups
        ks = [get(S, keys[m], nothing) for m in methods]
        any(isnothing, ks) && error("missing group for $pname")
        points = sort(unique(Int(r["k"]) for r in ks[1].rows))
        for k in points
            row = Float64[]
            for g in ks
                r = findfirst(r -> Int(r["k"]) == k, g.rows)
                push!(row, r === nothing ? Inf : converged_cost(g.rows[r], field))
            end
            push!(problems, (pname, k)); push!(T, row)
        end
    end
    return problems, permutedims(reduce(hcat, T))
end

function profile(name, T, methods)
    τ, ρ = performance_profile(T)
    x = log2.(τ); xmax = max(maximum(x), 1.0)
    fig = plot(; xlabel="\$\\log_2 \\tau\$", ylabel="fraction of problems", legend=:bottomright,
               xlims=(0, xmax), ylims=(0, 1.02), STYLE...)
    for (s, m) in enumerate(methods)
        plot!(fig, vcat(x, xmax), vcat(ρ[:, s], ρ[end, s]); seriestype=:steppost, label=LABEL[m],
              color=OKABE_ITO[s], linestyle=(:solid, :dash, :dot, :dashdot)[s], lw=2)
    end
    mkpath(TABLES); f = joinpath(TABLES, "$(name)_$(PROTOCOL).pdf"); savefig(fig, f); println("wrote ", f)
    say("  $(size(T, 1)) problems; method: ratio 1 / ≤ 2 / ≤ 4 / solved")
    for (s, m) in enumerate(methods)
        at(t) = (i = findlast(<=(t), τ); i === nothing ? 0.0 : ρ[i, s])
        say(@sprintf("  %-22s %.3f  %.3f  %.3f  %.3f", LABEL[m], at(1.0), at(2.0), at(4.0), ρ[end, s]))
    end
end

"Per method, the instances of the problems with ratio 1 (cheapest, ties included) and with ratio > 4."
function breakdown(problems, T, methods)
    best = minimum(T; dims=2)
    for (s, m) in enumerate(methods)
        for (label, sel) in (("ratio 1", i -> T[i, s] == best[i]), ("ratio > 4", i -> T[i, s] > 4best[i]))
            idx = filter(sel, 1:size(T, 1))
            counts = Dict{String,Int}()
            foreach(i -> counts[problems[i][1]] = get(counts, problems[i][1], 0) + 1, idx)
            say(@sprintf("    %-22s %-9s %3d: ", LABEL[m], label, length(idx)),
                    join(["$p $(counts[p])" for p in sort(collect(keys(counts)))], ", "))
        end
    end
end

function main()
    R = summarize_task("real"); C = summarize_task("competitors"); N = summarize_task("nonconvex")
    S = merge(R, C, N)

    convex_methods = ["blocks|linear", "block0|linear", "fs|linear", "fsbb|linear"]
    groups = Any[]
    for name in REAL
        push!(groups, (name, Dict(m => "real|$name|$(split(m, '|')[2])|$(split(m, '|')[1])" for m in convex_methods)))
    end
    for n in (1000, 2000, 5000), c in (0.0, 1.0)
        push!(groups, ("synthetic n=$n c=$c", Dict(m => "competitors|n=$n|c=$c|$(split(m, '|')[1])" for m in convex_methods)))
    end
    for (field, tag) in (("grad_evals", "grad"), ("elapsed", "time"))
        problems, T = cost_matrix(S, groups, convex_methods, field)
        say("convex, ", field); profile("pp_convex_$tag", T, convex_methods); breakdown(problems, T, convex_methods)
    end

    cauchy_methods = ["blocks|linear", "blocks|hess", "block0|linear", "fsbb|linear"]
    groups = Any[]
    for name in vcat(REAL, ["synthetic|c=0.0"])
        push!(groups, (name, Dict(m => "nonconvex|cauchy|$name|$(split(m, '|')[2])|$(split(m, '|')[1])" for m in cauchy_methods)))
    end
    for (field, tag) in (("grad_evals", "grad"), ("elapsed", "time"))
        problems, T = cost_matrix(S, groups, cauchy_methods, field)
        say("cauchy, ", field); profile("pp_cauchy_$tag", T, cauchy_methods); breakdown(problems, T, cauchy_methods)
    end
    file = joinpath(TABLES, "profiles_$(PROTOCOL).txt"); write(file, String(take!(REPORT))); println("wrote ", file)
end

main()
