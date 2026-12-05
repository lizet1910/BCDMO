# Summaries and LaTeX tables of the main text, and Fig. fig:dispersao.
#
#   julia --project=experiments experiments/analysis/tables.jl [protocol]
#
# protocol: current (default) or original; labels in English. For each task, writes
# experiments/results/<task>/summary_<protocol>.csv (one line per group of runs: medians over the starting
# points, including runs that did not converge, quartiles, number of converged runs, largest residual of
# condition (7)) and experiments/tables/<label>_<protocol>.tex (body of the table, between \midrule
# and \bottomrule). Asterisk: not every run of the group converged.

include(joinpath(@__DIR__, "summaries.jl"))
using Plots

# ---------------------------------------------------------------------------
# tables
# ---------------------------------------------------------------------------

function table_rules(S)
    problems = [("family1_r2", "Family 1, \$r=2\$"), ("family1_r3", "Family 1, \$r=3\$"),
                ("family2_w0", "Family 2, \$\\omega=0\$"), ("family2_w1", "Family 2, \$\\omega=1\$")]
    variants = [("rule_i", "(i)"), ("rule_ii", "(ii)"), ("blocks", "(iii)"), ("block0", "block 0 only")]
    L = String[]
    for (i, (p, plabel)) in enumerate(problems)
        i > 1 && push!(L, "\\midrule")
        for (j, (m, mlabel)) in enumerate(variants)
            g = get(S, "rules|$p|$m", nothing); g === nothing && continue
            push!(L, "$(j == 1 ? plabel : "") & $mlabel & $(fint(g.med["iter"])) & $(fint(g.med["fevals"])) & " *
                     "$(fint(g.med["grad_evals"])) & $(fint(g.med["block0_steps"])) & $(ftime(g.med["elapsed"]))$(star(g)) \\\\")
        end
    end
    write_table("tab_regras", L)
end

function table_scales(S, C)
    L = String[]
    for (n, cs) in ((50, (0.0, 0.5, 1.0, 1.5)), (1000, (0.0, 1.0)), (2000, (0.0, 1.0)), (5000, (0.0, 1.0))), c in cs
        src, pre = n == 50 ? (S, "scales|n=50|c=$c") : (C, "competitors|n=$n|c=$c")
        b = get(src, "$pre|blocks", nothing); z = get(src, "$pre|block0", nothing)
        ii = n == 50 ? get(S, "$pre|rule_ii", nothing) : n == 1000 ? get(S, "scales|n=1000|c=$c|rule_ii", nothing) : nothing
        f(g, k) = g === nothing ? "--" : (k == "elapsed" ? ftime(g.med[k]) : fint(g.med[k])) * star(g)
        push!(L, "$n & $(cfmt(c)) & $(fdec(indicator("synthetic|n=$n|c=$c"), 2)) & $(f(b, "grad_evals")) & $(f(b, "elapsed")) & " *
                 "$(f(ii, "grad_evals")) & $(f(z, "grad_evals")) & $(f(z, "elapsed")) \\\\")
    end
    write_table("tab_escalas", L)
end

function table_competitors(C)
    Lg = String[]; Lt = String[]
    methods = ("blocks", "block0", "fs", "fsbb")
    for n in (1000, 2000, 5000), c in (0.0, 1.0)
        gs = [get(C, "competitors|n=$n|c=$c|$m", nothing) for m in methods]
        cell(g, k) = g === nothing ? "--" : (k == "elapsed" ? ftime(g.med[k]) : fint(g.med[k])) * star(g)
        push!(Lg, "$n & $(cfmt(c)) & " * join([cell(g, "grad_evals") for g in gs], " & ") * " & " *
                  join([cell(g, "matrix_passes") for g in gs], " & ") * " \\\\")
        push!(Lt, "$n & $(cfmt(c)) & " * join([cell(g, "elapsed") for g in gs], " & ") * " \\\\")
    end
    write_table("tab_concorrentes", Lg); write_table("tab_concorrentes-tempo", Lt)
    # Tab. 2 of Sec. 5 (n ≥ 1000): gradients and time of the four methods side by side
    Ls = String[]
    for n in (1000, 2000, 5000), c in (0.0, 1.0)
        gs = [get(C, "competitors|n=$n|c=$c|$m", nothing) for m in methods]
        cell(g, k) = g === nothing ? "--" : (k == "elapsed" ? ftime(g.med[k]) : fint(g.med[k])) * star(g)
        push!(Ls, "$n & $(cfmt(c)) & " * join([cell(g, "grad_evals") for g in gs], " & ") * " & " *
                  join([cell(g, "elapsed") for g in gs], " & ") * " \\\\")
    end
    write_table("tab_sinteticas", Ls)
end

function table_real(R)
    Lg = String[]; Lt = String[]
    cols = [("blocks", "linear"), ("blocks", "hess"), ("block0", "linear"), ("block0", "hess_total"), ("fs", "linear"), ("fsbb", "linear")]
    rows = [(name, "real|$name", "real|$name|a") for name in ("ch6-6-b3", "ch7-8-b2", "mk10-b3", "Franz5", "Franz6", "Franz7",
                                                              "Franz8", "Franz9", "Franz10")]
    append!(rows, [("Synthetic, \$c=$(cfmt(c))\$", "real|synthetic|c=$c", "synthetic|n=2000|c=$c")
                   for c in (0.0, 1.0)])
    for (lab, pre, ikey) in rows
        gs = [get(R, "$pre|$model|$m", nothing) for (m, model) in cols]
        cell(g, k) = g === nothing ? "--" : (k == "elapsed" ? ftime(g.med[k]) : fint(g.med[k])) * star(g)
        push!(Lg, "$lab & $(fdec(indicator(ikey), 2)) & " * join([cell(g, "grad_evals") for g in gs], " & ") * " \\\\")
        push!(Lt, "$lab & " * join([cell(g, "elapsed") for g in gs], " & ") * " \\\\")
    end
    write_table("tab_grad", Lg); write_table("tab_tempo", Lt)
end

function table_nonconvex(N)
    Lg = String[]; Lt = String[]
    cols = [("blocks", "linear"), ("blocks", "hess"), ("block0", "linear"), ("fsbb", "linear")]
    names = ["ch6-6-b3", "ch7-8-b2", "mk10-b3", "Franz5", "Franz6", "Franz7", "Franz8", "Franz9", "Franz10", "synthetic|c=0.0"]
    cell(g, k) = g === nothing ? "--" : (k == "elapsed" ? ftime(g.med[k]) : fint(g.med[k])) * star(g)
    for name in names
        lab = name == "synthetic|c=0.0" ? "Synthetic, \$c=0\$" : name
        gp = [get(N, "nonconvex|power|$name|$model|$m", nothing) for (m, model) in cols]
        gc = [get(N, "nonconvex|cauchy|$name|$model|$m", nothing) for (m, model) in cols]
        p5 = gc[2] === nothing ? "--" : fint(gc[2].med["doublings_step5"])
        push!(Lg, "$lab & " * join([cell(g, "grad_evals") for g in gp], " & ") * " & " *
                  join([cell(g, "grad_evals") for g in gc], " & ") * " & $p5 \\\\")
        push!(Lt, "$lab & " * join([cell(g, "elapsed") for g in gp], " & ") * " & " *
                  join([cell(g, "elapsed") for g in gc], " & ") * " \\\\")
    end
    write_table("tab_naoconvexo", Lg); write_table("tab_naoconvexo-tempo", Lt)
    # Tab. 3 of Sec. 5 (Cauchy loss only): gradients, time and doublings in Step 5
    Lc = String[]
    for name in names
        lab = name == "synthetic|c=0.0" ? "Synthetic, \$c=0\$" : name
        gc = [get(N, "nonconvex|cauchy|$name|$model|$m", nothing) for (m, model) in cols]
        p5 = gc[2] === nothing ? "--" : fint(gc[2].med["doublings_step5"])
        push!(Lc, "$lab & " * join([cell(g, "grad_evals") for g in gc], " & ") * " & " *
                  join([cell(g, "elapsed") for g in gc], " & ") * " & $p5 \\\\")
    end
    write_table("tab_cauchy", Lc)
end

"Fig. fig:dispersao: ratio of the medians of gradients (blocks / block 0 only) against L/L̄."
function figure_scatter(S, C, R, N)
    series = Dict{String,Vector{Tuple{Float64,Float64}}}()
    ratio(b, z) = (b === nothing || z === nothing) ? nothing : b.med["grad_evals"] / z.med["grad_evals"]
    add!(s, x, y) = y === nothing || isnan(x) || push!(get!(series, s, Tuple{Float64,Float64}[]), (x, y))
    for c in (0.0, 0.5, 1.0, 1.5)
        add!("synthetic, n = 50", indicator("synthetic|n=50|c=$c"),
             ratio(get(S, "scales|n=50|c=$c|blocks", nothing), get(S, "scales|n=50|c=$c|block0", nothing)))
    end
    for n in (1000, 2000, 5000), c in (0.0, 1.0)
        add!("synthetic, n ≥ 1000", indicator("synthetic|n=$n|c=$c"),
             ratio(get(C, "competitors|n=$n|c=$c|blocks", nothing), get(C, "competitors|n=$n|c=$c|block0", nothing)))
    end
    for name in ("ch6-6-b3", "ch7-8-b2", "mk10-b3", "Franz5", "Franz6", "Franz7", "Franz8", "Franz9", "Franz10")
        add!("real, (a)", indicator("real|$name|a"),
             ratio(get(R, "real|$name|linear|blocks", nothing), get(R, "real|$name|linear|block0", nothing)))
        for (loss, s) in (("power", "real, (b)"), ("cauchy", "Cauchy, (b)"))
            add!(s, indicator("real|$name|b"), ratio(get(N, "nonconvex|$loss|$name|linear|blocks", nothing),
                                                     get(N, "nonconvex|$loss|$name|linear|block0", nothing)))
        end
    end
    add!("Cauchy, (b)", indicator("synthetic|n=2000|c=0.0|b"),
         ratio(get(N, "nonconvex|cauchy|synthetic|c=0.0|linear|blocks", nothing), get(N, "nonconvex|cauchy|synthetic|c=0.0|linear|block0", nothing)))
    isempty(series) && return
    plt = plot(; xlabel="L / mean of the L_j", ylabel="grad. blocks / grad. block 0 only",
                            yscale=:log10, legend=:outertopright, size=(700, 400))
    for (s, pts) in sort(collect(series); by=first)
        scatter!(plt, first.(pts), last.(pts); label=s)
    end
    hline!(plt, [1.0]; color=:gray, linestyle=:dash, label="")
    mkpath(TABLES)
    savefig(plt, joinpath(TABLES, "dispersao_indicador_global_$(PROTOCOL).pdf"))
end

function main()
    S = summarize_task("scales"); C = summarize_task("competitors"); R = summarize_task("real"); N = summarize_task("nonconvex")
    rules = summarize_task("rules")
    isempty(rules) || table_rules(rules)
    (isempty(S) && isempty(C)) || table_scales(S, C)
    isempty(C) || table_competitors(C)
    isempty(R) || table_real(R)
    isempty(N) || table_nonconvex(N)
    figure_scatter(S, C, R, N)
end
main()
