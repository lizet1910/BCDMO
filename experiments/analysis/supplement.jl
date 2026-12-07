# Tables, figures and numbers quoted in the text of the supplementary material.
#
#   julia --project=experiments experiments/analysis/supplement.jl [protocol]
#
# Reads the runs of the tasks rules, scales, competitors, real, real_eps3, nonconvex, sensitivity, acceptance,
# family2, fronts and cauchy_budget, results/time_profile/time_profile_<protocol>.csv and
# results/indicator/indicator*.csv (whatever exists). Writes in experiments/tables/ (suffix _<protocol>; labels in English):
#   tab_S1 … tab_S10   bodies of Tab. S1–S10 (columns in the order given in each function below);
#   tab_S2_metrics     Tab. S2, metrics of the fronts F1–F6;
#   fig_S1_grad, fig_S1_time (performance profiles), fig_S2_r2, fig_S2_r3 (fronts of Family 1),
#   fig_S3_ff1 (FF1), all in PDF;
#   supplement_<protocol>.txt   numbers quoted in the text (S1.1–S3.1, Cauchy comparisons of Sec. 5.5).
# Cells "median [q1; q3]" use quartiles with linear interpolation (type 7) over all the runs of the group,
# except where a function says "converged runs only".

include(joinpath(@__DIR__, "summaries.jl"))
using Plots

const REAL = ["ch6-6-b3", "ch7-8-b2", "mk10-b3", "Franz5", "Franz6", "Franz7", "Franz8", "Franz9", "Franz10"]
const REPORT = IOBuffer()
say(args...) = (println(REPORT, args...); println(args...))

fval(r) = parse.(Float64, split(string(r["F"])))
converged(rs) = filter(r -> string(r["status"]) == "converged", rs)
values_of(g, f; only_converged=false) = g === nothing ? Float64[] :
    Float64.([r[f] for r in (only_converged ? converged(g.rows) : g.rows)])
"median [q1; q3] of v (\"--\" if empty)."
mq(v) = isempty(v) ? "--" : "$(fint(median_(v))) [$(fint(quantile_(v, 0.25))); $(fint(quantile_(v, 0.75)))]"
med(v) = isempty(v) ? NaN : median_(v)
"Plain integer and time for the text report (no LaTeX)."
pint(x) = isnan(x) ? "--" : string(round(Int, x, RoundNearestTiesUp))
ptime(t) = isnan(t) ? "--" : @sprintf("%.4g", t)

const REAL_COLS = [("blocks", "linear"), ("blocks", "hess"), ("block0", "linear"), ("block0", "hess_total"),
                   ("fs", "linear"), ("fsbb", "linear")]
const NC_COLS = [("blocks", "linear"), ("blocks", "hess"), ("block0", "linear"), ("fsbb", "linear")]
synthetic_label(c) = "Synthetic, \$c=$(cfmt(c))\$"

# ---------------------------------------------------------------------------
# Tab. S1, S3–S10
# ---------------------------------------------------------------------------

"Tab. S1 (ε = 1e-3): instance & median grad. of the 5 methods & median time of the 5 methods."
function table_S1_S6(E)
    cols = [("blocks", "linear"), ("blocks", "hess"), ("block0", "linear"), ("fs", "linear"), ("fsbb", "linear")]
    L1 = String[]; L6 = String[]
    for name in REAL
        gs = [get(E, "real|$name|$model|$m|eps=0.001", nothing) for (m, model) in cols]
        push!(L1, "$name & " * join([g === nothing ? "--" : fint(g.med["grad_evals"]) * star(g) for g in gs], " & ") * " & " *
                  join([g === nothing ? "--" : ftime(g.med["elapsed"]) for g in gs], " & ") * " \\\\")
        push!(L6, "$name & " * join([mq(values_of(g, "grad_evals")) for g in gs], " & ") * " \\\\")
    end
    write_table("tab_S1", L1); write_table("tab_S6", L6)
end

"Tab. S3 (tab:regras): problem & variant & grad. median [q1; q3]."
function table_S3(Ru)
    problems = [("family1_r2", "Family 1, \$r=2\$"), ("family1_r3", "Family 1, \$r=3\$"),
                ("family2_w0", "Family 2, \$\\omega=0\$"), ("family2_w1", "Family 2, \$\\omega=1\$")]
    L = String[]
    for (p, plabel) in problems
        push!(L, "$plabel & " * join([mq(values_of(get(Ru, "rules|$p|$m", nothing), "grad_evals"))
                                      for m in ("rule_i", "rule_ii", "blocks", "block0")], " & ") * " \\\\")
    end
    write_table("tab_S3", L)
end

"Tab. S4 (tab:escalas and tab:concorrentes): n & c & grad. median [q1; q3] of blocks, rule (ii), block 0 only, FS, FS-BB."
function table_S4(S, C)
    L = String[]
    for (n, cs) in ((50, (0.0, 0.5, 1.0, 1.5)), (1000, (0.0, 1.0)), (2000, (0.0, 1.0)), (5000, (0.0, 1.0))), c in cs
        src, pre = n == 50 ? (S, "scales|n=50|c=$c") : (C, "competitors|n=$n|c=$c")
        ii = n == 50 ? get(S, "$pre|rule_ii", nothing) : n == 1000 ? get(S, "scales|n=1000|c=$c|rule_ii", nothing) : nothing
        gs = [get(src, "$pre|blocks", nothing), ii, get(src, "$pre|block0", nothing), get(src, "$pre|fs", nothing),
              get(src, "$pre|fsbb", nothing)]
        push!(L, "$n & $(cfmt(c)) & " * join([mq(values_of(g, "grad_evals")) for g in gs], " & ") * " \\\\")
    end
    write_table("tab_S4", L)
end

real_rows() = [[(name, "real|$name", true) for name in REAL]; [(synthetic_label(c), "real|synthetic|c=$c", false) for c in (0.0, 1.0)]]

"""
Tab. S5 (tab:grad, grad. median [q1; q3]), S9 (median over the runs of fevals/iter) and S10 (median of the
matrix passes): instance & the 6 columns of tab:grad. Real matrices: converged runs only.
"""
function table_S5_S9_S10(R)
    L5 = String[]; L9 = String[]; L10 = String[]
    for (lab, pre, isreal) in real_rows()
        gs = [get(R, "$pre|$model|$m", nothing) for (m, model) in REAL_COLS]
        runs(g) = g === nothing ? Dict{String,Any}[] : (isreal ? converged(g.rows) : g.rows)
        push!(L5, "$lab & " * join([mq(Float64.([r["grad_evals"] for r in runs(g)])) for g in gs], " & ") * " \\\\")
        push!(L9, "$lab & " * join([(v = [r["fevals"] / r["iter"] for r in runs(g)]; isempty(v) ? "--" : fdec(med(v), 2))
                                    for g in gs], " & ") * " \\\\")
        isreal && push!(L10, "$lab & " * join([(v = Float64.([r["matrix_passes"] for r in runs(g)]); isempty(v) ? "--" : fint(med(v)))
                                               for g in gs], " & ") * " \\\\")
    end
    write_table("tab_S5", L5); write_table("tab_S9", L9); write_table("tab_S10", L10)
end

"Tab. S7 (tab:naoconvexo): instance & grad. median [q1; q3], 4 methods with the convex loss & 4 with Cauchy."
function table_S7(N)
    L = String[]
    for name in [REAL; "synthetic|c=0.0"]
        lab = name == "synthetic|c=0.0" ? synthetic_label(0.0) : name
        cells = [mq(values_of(get(N, "nonconvex|$loss|$name|$model|$m", nothing), "grad_evals"))
                 for loss in ("power", "cauchy") for (m, model) in NC_COLS]
        push!(L, "$lab & " * join(cells, " & ") * " \\\\")
    end
    write_table("tab_S7", L)
end

"""
Tab. S8, blocks with first- and second-order models: section & instance & (iter, steps in block 0, rejections
in Step 6 per iteration, doublings in Step 5) for the first order & the same for the second order. Medians over
the runs; rejections per iteration = median of (doublings − doublings_step5)/iter.
"""
function table_S8(R, E, N)
    L = String[]
    cell(g) = g === nothing ? "-- & -- & -- & --" :
        "$(fint(g.med["iter"])) & $(fint(g.med["block0_steps"])) & " *
        "$(fdec(med([(r["doublings"] - r["doublings_step5"]) / r["iter"] for r in g.rows]), 2)) & $(fint(g.med["doublings_step5"]))"
    sections = [("Real, (a)", [(lab, "$pre|linear|blocks", "$pre|hess|blocks", R) for (lab, pre, _) in real_rows()]),
                ("Real, (a), \$\\epsilon=10^{-3}\$", [(name, "real|$name|linear|blocks|eps=0.001", "real|$name|hess|blocks|eps=0.001", E) for name in REAL]),
                ("(b), convex", [(name, "nonconvex|power|$name|linear|blocks", "nonconvex|power|$name|hess|blocks", N) for name in REAL]),
                ("(b), Cauchy-type", [(name == "synthetic|c=0.0" ? synthetic_label(0.0) : name,
                                                              "nonconvex|cauchy|$name|linear|blocks", "nonconvex|cauchy|$name|hess|blocks", N)
                                                             for name in [REAL; "synthetic|c=0.0"]])]
    for (i, (sec, rows)) in enumerate(sections)
        i > 1 && push!(L, "\\midrule")
        for (j, (lab, k1, k2, src)) in enumerate(rows)
            push!(L, "$(j == 1 ? sec : "") & $lab & $(cell(get(src, k1, nothing))) & $(cell(get(src, k2, nothing))) \\\\")
        end
    end
    write_table("tab_S8", L)
end

# ---------------------------------------------------------------------------
# Figures S1–S3 and Tab. S2
# ---------------------------------------------------------------------------

const OKABE_ITO = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#000000"]
const STYLE = (guidefontsize=12, tickfontsize=10, legendfontsize=9, framestyle=:box, grid=false, size=(500, 400),
               left_margin=3Plots.mm, bottom_margin=3Plots.mm, right_margin=3Plots.mm)
savefig_(p, name) = (mkpath(TABLES); f = joinpath(TABLES, "$(name)_$(PROTOCOL).pdf"); savefig(p, f); println("wrote ", f))
method_label(m, model) = Dict(("blocks", "linear") => "blocks, first order",
                              ("blocks", "hess") => "blocks, second order",
                              ("block0", "linear") => "block 0 only",
                              ("block0", "hess_total") => "block 0 only, second order",
                              ("fs", "linear") => "Fliege–Svaiter", ("fsbb", "linear") => "Fliege–Svaiter BB")[(m, model)]

"Fig. S1: performance profiles of grad. and time on the real matrices of tab:grad (problem = (matrix, point))."
function figure_S1(R)
    problems = [(name, k) for name in REAL for k in 1:20]
    for (field, name) in (("grad_evals", "fig_S1_grad"), ("elapsed", "fig_S1_time"))
        Tm = fill(Inf, length(problems), length(REAL_COLS))
        for (s, (m, model)) in enumerate(REAL_COLS), name_ in REAL
            g = get(R, "real|$name_|$model|$m", nothing); g === nothing && continue
            for r in converged(g.rows)
                Tm[findfirst(==((name_, Int(r["k"]))), problems), s] = Float64(r[field])
            end
        end
        τ, ρ = performance_profile(Tm)
        x = log2.(τ); xmax = maximum(x)
        fig = plot(; xlabel="\$\\log_2 \\tau\$", ylabel="fraction of runs", legend=:bottomright,
                   xlims=(0, xmax), ylims=(0, 1.02), STYLE...)
        for (s, (m, model)) in enumerate(REAL_COLS)
            plot!(fig, vcat(x, xmax), vcat(ρ[:, s], ρ[end, s]); seriestype=:steppost, label=method_label(m, model),
                  color=OKABE_ITO[s], linestyle=(:solid, :solid, :dash, :dash, :dot, :dashdot)[s], lw=2)
        end
        savefig_(fig, name)
        say("S2.3 profile of $field ($(length(problems)) problems): fraction with ratio 1, ≤ 2 and finite")
        for (s, (m, model)) in enumerate(REAL_COLS)
            at(t) = (i = findlast(<=(t), τ); i === nothing ? 0.0 : ρ[i, s])
            say(@sprintf("  %-28s %.3f  %.3f  %.3f", method_label(m, model), at(1.0), at(2.0), ρ[end, s]))
        end
    end
end

"F of the runs of a group of the task fronts, as an r × N matrix in the order of the starting points."
front(Fr, key) = (g = get(Fr, key, nothing); g === nothing ? nothing :
                  (rs = sort(g.rows; by=r -> Int(r["k"])); reduce(hcat, [fval(r) for r in rs])))

function color_limits(z)
    v = sort(collect(z)); m = length(v)
    lo = v[max(1, ceil(Int, 0.02 * m))]; hi = v[min(m, floor(Int, 0.98 * m) + 1)]
    return lo < hi ? (lo, hi) : (v[1], v[end])
end

"Fig. S2 (fronts of Family 1, nondominated points) and the numbers of S1.1 and S3.1."
function figure_S2(Fr)
    for (key, name, r) in (("fronts|S2_r2|blocks", "fig_S2_r2", 2), ("fronts|S2_r3|blocks", "fig_S2_r3", 3))
        F = front(Fr, key); F === nothing && continue
        nd = nondominated(F)
        p = r == 2 ? scatter(F[1, nd], F[2, nd]; ms=4, markerstrokewidth=0.3, color=OKABE_ITO[1], legend=false,
                             xlabel="\$f_1\$", ylabel="\$f_2\$", STYLE...) :
                     scatter(F[1, nd], F[2, nd]; marker_z=F[3, nd], color=:viridis, clims=color_limits(F[3, nd]), ms=4,
                             markerstrokewidth=0.3, legend=false, colorbar=true, xlabel="\$f_1\$", ylabel="\$f_2\$", STYLE...)
        savefig_(p, name)
        g = Fr[key]
        say(@sprintf("S3.1 r = %d: %d runs, %d converged, %d nondominated; medians iter %s, fevals %s, block 0 %s; Σ block 0 / Σ iter = %.4f; largest residual of (7) %.2e", r, g.runs, g.converged, length(nd),
                     pint(g.med["iter"]), pint(g.med["fevals"]), pint(g.med["block0_steps"]),
                     sum(Float64(x["block0_steps"]) for x in g.rows) / sum(Float64(x["iter"]) for x in g.rows), g.max_residual))
    end
end

const FRONT_METHODS = [("blocks", "Algorithm 1"), ("block0", "block 0 only"),
                       ("fsbb", "Fliege–Svaiter BB"), ("wsum", "weighted sum")]
front_key(case, m) = (m == "wsum" ? "fronts|$case|wsum|blocks" : "fronts|$case|$m") * (case == "F6" ? "|eps=0.001" : "")

"Tab. S2: case & method & converged & nondominated points & purity & Γ & Δ & hypervolume & total grad. & total time."
function table_S2(Fr)
    L = String[]
    for case in ("F1", "F2", "F3", "F4", "F5", "F6")
        Fs = [front(Fr, front_key(case, m)) for (m, _) in FRONT_METHODS]
        any(isnothing, Fs) && continue
        ms = front_metrics(Fs)
        length(L) > 0 && push!(L, "\\midrule")
        for (j, (m, lab)) in enumerate(FRONT_METHODS)
            g = Fr[front_key(case, m)]
            push!(L, "$(j == 1 ? case : "") & $lab & $(g.converged)/$(g.runs) & $(ms[j].points) & $(fdec(ms[j].purity)) & " *
                     "$(fdec(ms[j].Γ)) & $(fdec(ms[j].Δ)) & $(fdec(ms[j].hypervolume, 4)) & " *
                     "$(fint(sum(values_of(g, "grad_evals")))) & $(ftime(sum(values_of(g, "elapsed")))) \\\\")
        end
    end
    isempty(L) || write_table("tab_S2_metrics", L)
end

"Fig. S3: nondominated points of the four methods on FF1 and the exact front."
function figure_S3(Fr)
    Fs = [front(Fr, front_key("F6", m)) for (m, _) in FRONT_METHODS]
    any(isnothing, Fs) && return
    ts = range(-1, 1; length=400)
    fig = plot(1 .- exp.(-(1 .- ts) .^ 2), 1 .- exp.(-(1 .+ ts) .^ 2); color=:gray60, lw=1.5, label="exact front",
               xlabel="\$f_1\$", ylabel="\$f_2\$", legend=:bottomleft, STYLE...)
    marks = [(marker=:circle, ms=7, markercolor=:white, markerstrokecolor=OKABE_ITO[1], markerstrokewidth=1.3),
             (marker=:utriangle, ms=3.5, markercolor=OKABE_ITO[3], markerstrokewidth=0),
             (marker=:diamond, ms=3, markercolor=OKABE_ITO[6], markerstrokewidth=0),
             (marker=:xcross, ms=7, markercolor=OKABE_ITO[2], markerstrokewidth=2)]
    for (F, (_, lab), mk) in zip(Fs, FRONT_METHODS, marks)
        nd = nondominated(F); scatter!(fig, F[1, nd], F[2, nd]; label=lab, mk...)
    end
    savefig_(fig, "fig_S3_ff1")
end

# ---------------------------------------------------------------------------
# numbers quoted in the text
# ---------------------------------------------------------------------------

function report_medians(title, G, keys)
    say(title)
    say(@sprintf("  %-44s %6s %9s %9s %11s %9s %10s %9s", "group", "conv.", "iter", "fevals", "rejections", "grad.", "σ final", "time"))
    for k in keys
        g = get(G, k, nothing); g === nothing && continue
        rej = med([Float64(r["doublings"]) for r in g.rows])
        σf = med([Float64(r["σfinal"]) for r in g.rows if haskey(r, "σfinal")])
        say(@sprintf("  %-44s %3d/%-2d %9s %9s %11s %9s %10.3g %9s", k, g.converged, g.runs, pint(g.med["iter"]),
                     pint(g.med["fevals"]), pint(rej), pint(g.med["grad_evals"]), σf, ptime(g.med["elapsed"])))
    end
end

"S1.2 (ρ) and S1.3 (acceptance tests)."
function report_sensitivity_acceptance(Se, Ac)
    report_medians("S1.2 per-block rule: σ/√2 (blocks) and σ/2 (blocks_rho2); medians", Se, sort(collect(keys(Se))))
    report_medians("S1.3 acceptance tests (blocks_mixed, blocks, blocks_sigma); medians", Ac, sort(collect(keys(Ac))))
end

"S1.4: composition of the time (median over the runs of the fraction of each component)."
function report_time_profile()
    f = joinpath(RESULTS, "time_profile", "time_profile_$(PROTOCOL).csv"); isfile(f) || return
    rows = read_rows(f)
    comps = ("grad", "G", "sub", "F", "copy", "sync", "rest")
    say("S1.4 composition of the time (median of the fractions over the runs, %)")
    say(@sprintf("  %-40s %-7s %8s ", "instance", "method", "time") * join([@sprintf("%6s", c) for c in comps], " "))
    for inst in unique(string(r["instance"]) for r in rows), m in ("blocks", "block0", "fsbb")
        rs = filter(r -> string(r["instance"]) == inst && string(r["method"]) == m, rows)
        isempty(rs) && continue
        say(@sprintf("  %-40s %-7s %8.3f ", inst[1:min(end, 40)], m, med(Float64.([r["elapsed"] for r in rs]))) *
            join([@sprintf("%6.1f", 100 * med([r[c] / r["elapsed"] for r in rs])) for c in comps], " "))
    end
end

"S1.5: Family 2, fraction of steps in block 0 = Σ block-0 steps / Σ iterations, by overlap ω."
function report_family2(F2)
    say("S1.5 Family 2: ω, converged, Σ block 0 / Σ iter, median iter, median block-0 steps")
    for ω in (0.0, 0.05, 0.1, 0.25, 0.5, 0.75, 1.0)
        g = get(F2, "family2|w=$ω|blocks", nothing); g === nothing && continue
        say(@sprintf("  %.2f  %2d/%d  %.4f  %s  %s", ω, g.converged, g.runs,
                     sum(Float64(r["block0_steps"]) for r in g.rows) / sum(Float64(r["iter"]) for r in g.rows),
                     pint(g.med["iter"]), pint(g.med["block0_steps"])))
    end
end

"S2.1: block-0-only variants of tab:concorrentes (ρ = √2, ρ = 2, σ reset)."
function report_block0_variants(C)
    say("S2.1 block 0 only, variants: n, c, method, converged, median grad., median time")
    for n in (1000, 2000, 5000), c in (0.0, 1.0), m in ("block0", "block0_rho2", "block0_reset")
        g = get(C, "competitors|n=$n|c=$c|$m", nothing); g === nothing && continue
        say(@sprintf("  %4d  %.0f  %-13s %2d/%-2d %10s %9s", n, c, m, g.converged, g.runs, pint(g.med["grad_evals"]), ptime(g.med["elapsed"])))
    end
end

"S2.2: FS-BB against FS on tab:grad (ratio of the median grad., FS / FS-BB)."
function report_fs_fsbb(R)
    say("S2.2 median grad. FS / FS-BB (tab:grad)")
    for (lab, pre, _) in real_rows()
        a = get(R, "$pre|linear|fs", nothing); b = get(R, "$pre|linear|fsbb", nothing)
        (a === nothing || b === nothing) && continue
        say(@sprintf("  %-24s %8.2f", lab, a.med["grad_evals"] / b.med["grad_evals"]))
    end
end

"S2.5: local indicator and doublings per iteration of the blocks (Cauchy)."
function report_indicator(N)
    f = joinpath(RESULTS, "indicator", "indicator_local.csv")
    if isfile(f)
        say("S2.5 indicator L/L̄: instance, global (a), global (b), local (a) x0/final, (b) x0/final, Cauchy x0/final")
        for r in read_rows(f)
            say(@sprintf("  %-10s ", string(r["instance"])) * join([@sprintf("%7.2f", Float64(r[c])) for c in
                ("global_a", "global_b", "local_a_x0", "local_a_final", "local_b_x0", "local_b_final", "local_cauchy_x0", "local_cauchy_final")], " "))
        end
    end
    say("S2.5 median doublings per iteration, blocks of first order, construction (b): convex, Cauchy")
    for name in [REAL; "synthetic|c=0.0"]
        v = [(g = get(N, "nonconvex|$loss|$name|linear|blocks", nothing); g === nothing ? NaN :
              med([r["doublings"] / r["iter"] for r in g.rows])) for loss in ("power", "cauchy")]
        say(@sprintf("  %-16s %7.2f %7.2f", name, v...))
    end
end

"Relation of two points of objective space: (dominance, largest relative difference over the f_i)."
function compare_points(a, b)
    rel = maximum(abs.(a .- b) ./ min.(abs.(a), abs.(b)))
    dom = all(a .<= b) && any(a .< b) ? 1 : all(b .<= a) && any(b .< a) ? -1 : 0
    return dom, rel
end

"""
Sec. 5.5 (Cauchy loss, construction (b)): comparison of the final values of F from each starting point, for each
pair of methods (nine real matrices and the synthetic matrix c = 0); and the runs with a time budget on the
synthetic matrix c = 1. Relative difference of two points: max_i |a_i − b_i| / min(|a_i|, |b_i|). The "380
comparisons" of the text are the four pairs (blocks of first or second order) × (block 0 only, FS-BB).
"""
function report_cauchy(N, B)
    methods = [("blocks", "linear"), ("blocks", "hess"), ("block0", "linear"), ("fsbb", "linear")]
    say("Sec. 5.5, Cauchy: pairs (method a, method b), comparisons, mutually nondominated, largest relative difference " *
        "among them, largest relative difference among the dominated ones")
    total = zeros(Int, 2); totrel = zeros(2)
    for i in 1:4, j in i+1:4
        n = 0; nd = 0; relnd = 0.0; reld = 0.0
        for name in [REAL; "synthetic|c=0.0"]
            ga = get(N, "nonconvex|cauchy|$name|$(methods[i][2])|$(methods[i][1])", nothing)
            gb = get(N, "nonconvex|cauchy|$name|$(methods[j][2])|$(methods[j][1])", nothing)
            (ga === nothing || gb === nothing) && continue
            Fb = Dict(Int(r["k"]) => fval(r) for r in gb.rows)
            for r in ga.rows
                haskey(Fb, Int(r["k"])) || continue
                dom, rel = compare_points(fval(r), Fb[Int(r["k"])]); n += 1
                dom == 0 ? (nd += 1; relnd = max(relnd, rel)) : (reld = max(reld, rel))
            end
        end
        say(@sprintf("  %-22s %-22s %4d %4d %8.4f %8.4f", join(methods[i], "/"), join(methods[j], "/"), n, nd, relnd, reld))
        if i <= 2 && j >= 3
            total .+= (n, nd); totrel .= max.(totrel, (relnd, reld))
        end
    end
    say(@sprintf("  blocks × (block 0 only, FS-BB): %d comparisons, %d mutually nondominated, largest relative difference %.4f; dominated: largest %.4f",
                 total[1], total[2], totrel...))
    say("Sec. 5.5, Cauchy: median rejections in Step 6 per run (doublings − doublings_step5), blocks")
    for model in ("linear", "hess"), name in [REAL; "synthetic|c=0.0"]
        g = get(N, "nonconvex|cauchy|$name|$model|blocks", nothing); g === nothing && continue
        say(@sprintf("  %-7s %-16s %10s   doublings in Step 5: %s", model, name,
                     pint(med([Float64(r["doublings"] - r["doublings_step5"]) for r in g.rows])), pint(g.med["doublings_step5"])))
    end
    isempty(B) && return
    say("Sec. 5.5, Cauchy, synthetic c = 1, 300 s: method, status, final G (min, max), F at the final points")
    allF = Tuple{String,Int,Vector{Float64}}[]
    for (key, g) in sort(collect(B); by=first)
        G = Float64.([r["Gfinal"] for r in g.rows])
        say(@sprintf("  %-36s %s  G ∈ [%.3g, %.3g]", key, join(unique(string.(r["status"] for r in g.rows)), ","), minimum(G), maximum(G)))
        for r in sort(g.rows; by=r -> Int(r["k"]))
            push!(allF, (key, Int(r["k"]), fval(r)))
            say(@sprintf("      k = %d  F = (%.6e, %.6e)", Int(r["k"]), fval(r)...))
        end
    end
    dominated = 0; rel = 0.0
    for a in eachindex(allF), b in a+1:length(allF)
        d, x = compare_points(allF[a][3], allF[b][3]); dominated += d != 0; rel = max(rel, x)
    end
    say("  pairs of final points: $(length(allF) * (length(allF) - 1) ÷ 2), with dominance: $dominated, largest relative difference: " *
        @sprintf("%.4f", rel))
end

function main()
    S = summarize_task("scales"); C = summarize_task("competitors"); R = summarize_task("real")
    E = summarize_task("real_eps3"; prefix="real"); N = summarize_task("nonconvex"); Ru = summarize_task("rules")
    Se = summarize_task("sensitivity"); Ac = summarize_task("acceptance"); F2 = summarize_task("family2")
    Fr = summarize_task("fronts"); B = summarize_task("cauchy_budget")
    isempty(E) || table_S1_S6(E)
    isempty(Ru) || table_S3(Ru)
    (isempty(S) && isempty(C)) || table_S4(S, C)
    isempty(R) || (table_S5_S9_S10(R); figure_S1(R); report_fs_fsbb(R))
    isempty(N) || table_S7(N)
    (isempty(R) && isempty(E) && isempty(N)) || table_S8(R, E, N)
    if !isempty(Fr)
        figure_S2(Fr); table_S2(Fr); figure_S3(Fr)
    end
    report_sensitivity_acceptance(Se, Ac)
    report_time_profile()
    isempty(F2) || report_family2(F2)
    isempty(C) || report_block0_variants(C)
    report_indicator(N)
    isempty(N) || report_cauchy(N, B)
    file = joinpath(TABLES, "supplement_$(PROTOCOL).txt"); mkpath(TABLES)
    write(file, String(take!(REPORT))); println("wrote ", file)
end
main()
