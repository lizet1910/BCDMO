# Numbers quoted in the text of Sec. 5 of the manuscript that are not read directly from its tables: share of block 0,
# ratios between methods, the study of the column norms, relations of time in the two measurement sessions and the
# convex second-order model.
#
#   julia --project=experiments experiments/analysis/section5.jl [protocol]
#
# First session: tasks rules, scales, competitors, real, nonconvex and columns. Repetition: tasks timing and timing2,
# with the same run ids. A method is said to be faster than another when its median time is smaller in both sessions;
# otherwise the times are close. Ratios are printed as (first session, repetition). Writes
# experiments/tables/section5_<protocol>.txt. The comparisons of final points and the rejections in Step 6 with the
# Cauchy loss are in supplement.jl; the fractions of the performance profiles, in profiles.jl.

include(joinpath(@__DIR__, "summaries.jl"))

const REPORT = IOBuffer()
say(args...) = (println(REPORT, args...); println(args...))
const REAL = ["ch6-6-b3", "ch7-8-b2", "mk10-b3", "Franz5", "Franz6", "Franz7", "Franz8", "Franz9", "Franz10"]
med(v) = isempty(v) ? NaN : median_(v)
f2(x) = isnan(x) ? "--" : @sprintf("%.2f", x)
pct(x) = isnan(x) ? "--" : @sprintf("%.2f", 100x)

"Runs of a task file (protocol PROTOCOL) grouped by id without the starting point."
function groups(task)
    G = Dict{String,Vector{Dict{String,Any}}}()
    for r in task_rows(task)
        string(r["protocol"]) == PROTOCOL || continue
        g = join(filter(p -> !startswith(p, "k=") && p != PROTOCOL, split(string(r["id"]), '|')), '|')
        push!(get!(G, g, Dict{String,Any}[]), r)
    end
    return G
end

"Median of a field over the runs of a group (all runs, as in the tables); NaN if the group does not exist."
mf(S, g, f="elapsed") = haskey(S, g) ? med(Float64.([r[f] for r in S[g]])) : NaN

"Relation of the time of group a with group b in the two sessions, and the ratios time a / time b."
function relation(S1, S2, a, b)
    r1 = mf(S1, a) / mf(S1, b); r2 = mf(S2, a) / mf(S2, b)
    rel = r1 < 1 && r2 < 1 ? "faster" : r1 > 1 && r2 > 1 ? "slower" : "close"
    return "$rel ($(f2(r1)), $(f2(r2)))"
end

"Method with the smallest median time among `methods` (suffixes of the prefix p), in each session."
fastest(S1, S2, p, methods) = join([methods[argmin([mf(S, "$p|$m") for m in methods])] for S in (S1, S2)], ", ")

function report_repetition(S1, S2)
    say("Sec. 5.1, repetition (tasks timing and timing2): iterations, evaluations of F and equivalent gradients " *
        "compared with the first session, run by run")
    total = 0; same = 0; diff = String[]
    for (g, rs) in sort(collect(S2); by=first)
        first = Dict(Int(r["k"]) => r for r in get(S1, g, Dict{String,Any}[]))
        for r in rs
            total += 1; q = get(first, Int(r["k"]), nothing)
            if q !== nothing && all(Float64(r[f]) == Float64(q[f]) for f in ("iter", "fevals", "grad_evals"))
                same += 1
            else
                push!(diff, q === nothing ? "$g k=$(r["k"]): not in the first session" :
                            "$g k=$(r["k"]): status $(q["status"]) / $(r["status"]), iterations $(q["iter"]) / $(r["iter"])")
            end
        end
    end
    say("  runs: $total; identical: $same")
    foreach(d -> say("  differs: ", d), diff)
end

function report_block0(S1)
    say("Sec. 5.3, share of block 0 (Algorithm 1, rule per block, linear model, converged runs), in %: range over the " *
        "instances of the medians of steps in block 0 / accepted steps, gradients, matrix passes and time of block 0 / " *
        "total; largest share of gradients in one run")
    sets = [("rules (n <= 100)", g -> occursin(r"^rules\|[^|]+\|blocks$", g)),
            ("synthetic, n = 50", g -> occursin(r"^scales\|n=50\|[^|]+\|blocks$", g)),
            ("synthetic, n >= 1000", g -> occursin(r"^competitors\|[^|]+\|[^|]+\|blocks$", g)),
            ("real, construction (a)", g -> occursin(r"^real\|[^|]+\|linear\|blocks$", g)),
            ("real, construction (b), convex loss", g -> occursin(r"^nonconvex\|power\|[^|]+\|linear\|blocks$", g)),
            ("Cauchy loss (real and synthetic)", g -> occursin(r"^nonconvex\|cauchy\|.+\|linear\|blocks$", g))]
    share(r, a, b) = Float64(r[a]) / Float64(r[b])
    for (label, sel) in sets
        gs = [filter(r -> string(r["status"]) == "converged", rs) for (g, rs) in S1 if sel(g)]
        filter!(!isempty, gs); isempty(gs) && continue
        cols = [[med([share(r, a, b) for r in rs]) for rs in gs] for (a, b) in (("block0_steps", "iter"),
                ("grad_evals_block0", "grad_evals"), ("matrix_passes_block0", "matrix_passes"), ("elapsed_block0", "elapsed"))]
        top = maximum(share(r, "grad_evals_block0", "grad_evals") for rs in gs for r in rs)
        say(@sprintf("  %-38s %2d instances  steps %s–%s  grad. %s–%s  passes %s–%s  time %s–%s  largest %s", label, length(gs),
                     (x for c in cols for x in (pct(minimum(c)), pct(maximum(c))))..., pct(top)))
    end
end

function report_synthetic(S1, S2)
    others = ("block0", "fs", "fsbb")
    say("Sec. 5.4, synthetic matrices (task competitors): best competitor / blocks in gradients and in matrix passes; " *
        "block 0 only / blocks in gradients and in time; time of the blocks against each method; fastest method")
    for n in (1000, 2000, 5000), c in (0.0, 1.0)
        p = "competitors|n=$n|c=$c"
        best(f) = minimum(mf(S1, "$p|$m", f) for m in others) / mf(S1, "$p|blocks", f)
        say("  n = $n, c = $(cfmt(c)): grad. $(f2(best("grad_evals"))), passes $(f2(best("matrix_passes"))); block 0 only: " *
            "grad. $(f2(mf(S1, "$p|block0", "grad_evals") / mf(S1, "$p|blocks", "grad_evals"))), " *
            "time $(f2(mf(S1, "$p|block0") / mf(S1, "$p|blocks")))")
        say("    blocks against " * join(["$m $(relation(S1, S2, "$p|blocks", "$p|$m"))" for m in others], ", ") *
            "; block 0 only against blocks $(relation(S1, S2, "$p|block0", "$p|blocks")); fastest: " *
            fastest(S1, S2, p, ("blocks", others...)))
    end
    say("Sec. 5.4, column norms (task columns): blocks / block 0 only and blocks / FS-BB, in gradients and in time")
    for p in ("columns|synthetic|raw", "columns|synthetic|normalized", "columns|dense")
        q(m, f) = mf(S1, "$p|blocks", f) / mf(S1, "$p|$m", f)
        say("  $(p[9:end]): block 0 only grad. $(f2(q("block0", "grad_evals"))), time $(f2(q("block0", "elapsed"))); " *
            "FS-BB grad. $(f2(q("fsbb", "grad_evals"))), time $(f2(q("fsbb", "elapsed"))); " *
            "blocks against block 0 only $(relation(S1, S2, "$p|blocks", "$p|block0"))")
    end
end

function report_real(S1, S2)
    methods = ("linear|blocks", "linear|block0", "linear|fs", "linear|fsbb")
    say("Sec. 5.4, real matrices, construction (a), and synthetic n = 2000 (task real): best competitor / blocks in " *
        "gradients (first order); fastest first-order method; FS-BB against the fastest of the others; second order " *
        "of the blocks: gradients first / second order, time second / first order")
    for name in [REAL; "synthetic|c=0.0"; "synthetic|c=1.0"]
        p = "real|$name"
        best = minimum(mf(S1, "$p|$m", "grad_evals") for m in methods[2:end]) / mf(S1, "$p|linear|blocks", "grad_evals")
        rivals = [m for m in methods if m != "linear|fsbb"]
        r1 = mf(S1, "$p|linear|fsbb") / minimum(mf(S1, "$p|$m") for m in rivals)
        r2 = mf(S2, "$p|linear|fsbb") / minimum(mf(S2, "$p|$m") for m in rivals)
        say("  $name: grad. $(f2(best)); fastest: $(fastest(S1, S2, p, methods)); FS-BB / fastest other ($(f2(r1)), $(f2(r2))); " *
            "second order: grad. $(f2(mf(S1, "$p|linear|blocks", "grad_evals") / mf(S1, "$p|hess|blocks", "grad_evals"))), " *
            "time $(relation(S1, S2, "$p|hess|blocks", "$p|linear|blocks"))")
    end
end

function report_cauchy(S1, S2)
    methods = ("linear|blocks", "hess|blocks", "linear|block0", "linear|fsbb")
    say("Sec. 5.5, Cauchy loss (task nonconvex): best of block 0 only and FS-BB / blocks in gradients (first order); " *
        "blocks (first order) against FS-BB in time; fastest method; second order: gradients first / second order, " *
        "time second / first order")
    for name in [REAL; "synthetic|c=0.0"]
        p = "nonconvex|cauchy|$name"
        b1 = mf(S1, "$p|linear|blocks", "grad_evals")
        best = min(mf(S1, "$p|linear|block0", "grad_evals"), mf(S1, "$p|linear|fsbb", "grad_evals")) / b1
        say("  $name: grad. $(f2(best)); blocks against FS-BB $(relation(S1, S2, "$p|linear|blocks", "$p|linear|fsbb")); " *
            "fastest: $(fastest(S1, S2, p, methods)); second order: grad. $(f2(b1 / mf(S1, "$p|hess|blocks", "grad_evals"))), " *
            "time $(relation(S1, S2, "$p|hess|blocks", "$p|linear|blocks"))")
    end
end

function main()
    S1 = merge((groups(t) for t in ("rules", "scales", "competitors", "real", "nonconvex", "columns"))...)
    S2 = merge(groups("timing"), groups("timing2"))
    report_repetition(S1, S2)
    report_block0(S1)
    report_synthetic(S1, S2)
    report_real(S1, S2)
    report_cauchy(S1, S2)
    file = joinpath(TABLES, "section5_$(PROTOCOL).txt"); mkpath(TABLES)
    write(file, String(take!(REPORT))); println("wrote ", file)
end
main()
