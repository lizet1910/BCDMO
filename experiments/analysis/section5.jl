# Numbers quoted in the text of Sec. 5 of the manuscript that are not read directly from its tables: provenance and
# status of the runs, the example of the Introduction, share of block 0, ratios between the rules and between methods,
# the study of the column norms, dimensions of the real matrices, relations of time in the two measurement sessions,
# the convex second-order model and the runs of 300 s with the Cauchy loss and c = 1.
#
#   julia --project=experiments experiments/analysis/section5.jl [protocol]
#
# First session: tasks rules, scales, competitors, real, nonconvex and columns. Repetition: task timing, with the
# same run ids. A method is said to be faster than another when its median time is smaller in both sessions;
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

"Provenance of the runs of each task (without the date), and the first and last dates."
function report_provenance(tasks)
    say("Provenance of the runs (commit, Julia, BLAS threads, machine, processor) and dates, per task")
    for t in tasks
        rows = filter(r -> string(r["protocol"]) == PROTOCOL, task_rows(t))
        isempty(rows) && (say("  $t: no runs"); continue)
        provs = unique(replace(string(r["provenance"]), r";date=.*" => "") for r in rows)
        dates = sort([match(r"date=(.*)", string(r["provenance"])).captures[1] for r in rows])
        say("  $t: $(length(rows)) runs, $(dates[1]) to $(dates[end]); ", join(provs, " | "))
    end
end

"Load of the machine during each session (experiments/run_all.sh): largest 1-minute load average and the minutes in
which processes of other users above 20% CPU were seen."
function report_load()
    say("Load of the machine during the sessions (results/load): minutes recorded, largest 1-minute load average, " *
        "minutes with processes of other users above 20% CPU")
    for s in (1, 2)
        file = joinpath(RESULTS, "load", "session$s.txt")
        isfile(file) || (say("  session $s: no file"); continue)
        L = [split(l) for l in eachline(file) if !isempty(strip(l))]
        isempty(L) && (say("  session $s: empty"); continue)
        foreign = filter(l -> length(l) > 4, L)
        say("  session $s: $(length(L)) minutes, $(L[1][1]) to $(L[end][1]); largest load $(maximum(parse(Float64, l[2]) for l in L)); " *
            "with other processes: $(length(foreign))", isempty(foreign) ? "" : " (" * join(unique(join(split(x, ':')[1:2], ':') for l in foreign for x in l[5:end]), " ") * ")")
    end
end

"Status of the runs of each task: counts of each status, runs with blocks removed by the safeguards, groups with runs
that did not converge."
function report_status(tasks)
    say("Status of the runs, per task: counts of each status (maxiter = limit of iterations), runs with numerical " *
        "discards (blocks removed by the safeguards); groups with runs that did not converge")
    for t in tasks
        G = groups(t); rows = reduce(vcat, values(G); init=Dict{String,Any}[])
        isempty(rows) && continue
        st = Dict{String,Int}(); foreach(r -> st[string(r["status"])] = get(st, string(r["status"]), 0) + 1, rows)
        nd = count(r -> Float64(r["numerical_discards"]) > 0, rows)
        say("  $t: $(length(rows)) runs; ", join(["$k $(st[k])" for k in sort(collect(keys(st)))], ", "),
            "; with numerical discards: $nd")
        for (g, rs) in sort(collect(G); by=first)
            bad = filter(r -> string(r["status"]) != "converged", rs)
            isempty(bad) || say("    $g: $(length(rs) - length(bad))/$(length(rs)) converged; ",
                                join(sort(unique(string(r["status"]) for r in bad)), ", "))
        end
    end
end

"Relation of the time of group a with group b in the two sessions, and the ratios time a / time b."
function relation(S1, S2, a, b)
    r1 = mf(S1, a) / mf(S1, b); r2 = mf(S2, a) / mf(S2, b)
    rel = r1 < 1 && r2 < 1 ? "faster" : r1 > 1 && r2 > 1 ? "slower" : "close"
    return "$rel ($(f2(r1)), $(f2(r2)))"
end

"Method with the extreme (`pick` = argmin or argmax) median time among `methods` (suffixes of the prefix p) in session
S; -- if a method has no runs in S."
function extreme(S, p, methods, pick)
    t = [mf(S, "$p|$m") for m in methods]
    return any(isnan, t) ? "--" : methods[pick(t)]
end
"Fastest method among `methods` in each session."
fastest(S1, S2, p, methods) = join([extreme(S, p, methods, argmin) for S in (S1, S2)], ", ")
"Slowest method among `methods` in each session."
slowest(S1, S2, p, methods) = join([extreme(S, p, methods, argmax) for S in (S1, S2)], ", ")

function report_repetition(S1, S2)
    say("Sec. 5.1, repetition (task timing): iterations, evaluations of F and equivalent gradients " *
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

function report_intro()
    say("Sec. 5.3, example of the Introduction (task intro): every accepted step is in block 0 when block0_steps = iter " *
        "and there are no numerical discards")
    for (g, rs) in groups("intro"), r in rs
        say("  $g k=$(r["k"]): status $(r["status"]), iterations $(r["iter"]), steps in block 0 $(r["block0_steps"]), " *
            "numerical discards $(r["numerical_discards"]), evaluations of F $(r["fevals"]), G_0 final $(r["Gfinal"]); " *
            "only block 0: $(Int(r["block0_steps"]) == Int(r["iter"]) && Int(r["numerical_discards"]) == 0)")
    end
end

function report_rules(S1, S2)
    say("Sec. 5.3, rules (task rules, Tab. 1): rule (i) / per-block rule and rule (ii) / per-block rule in gradients; " *
        "block 0 only / per-block rule in gradients and evaluations of F; median times (first session, repetition)")
    for name in ("family1_r2", "family1_r3", "family2_w0", "family2_w1")
        p = "rules|$name"
        q(m, f="grad_evals") = mf(S1, "$p|$m", f) / mf(S1, "$p|blocks", f)
        times = join(["$m ($(@sprintf("%.4f", mf(S1, "$p|$m"))), $(@sprintf("%.4f", mf(S2, "$p|$m"))))"
                      for m in ("rule_i", "rule_ii", "blocks", "block0")], ", ")
        say("  $name: (i) $(f2(q("rule_i"))), (ii) $(f2(q("rule_ii"))); block 0 only grad. $(f2(q("block0"))), " *
            "F $(f2(q("block0", "fevals"))); times $times; fastest: " *
            fastest(S1, S2, p, ("rule_i", "rule_ii", "blocks", "block0")))
    end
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
            fastest(S1, S2, p, ("blocks", others...)) * "; slowest: " * slowest(S1, S2, p, ("blocks", others...)))
        for v in ("block0_rho2", "block0_reset")
            haskey(S1, "$p|$v") || continue
            ratio(f, b="blocks") = f2(mf(S1, "$p|$v", f) / mf(S1, "$p|$b", f))
            say("    $v / blocks: grad. $(ratio("grad_evals")), passes $(ratio("matrix_passes")), time " *
                "$(relation(S1, S2, "$p|$v", "$p|blocks")); against block 0 only: grad. $(ratio("grad_evals", "block0")), " *
                "time $(relation(S1, S2, "$p|$v", "$p|block0"))")
        end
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
    p = "real|synthetic|c=1.0"
    say("  synthetic|c=1.0, time of each method that updates all the variables against the blocks of second order: ",
        join(["$m $(relation(S1, S2, "$p|linear|$m", "$p|hess|blocks"))" for m in ("block0", "fs", "fsbb")], ", "))
end

function report_matrices()
    file = joinpath(RESULTS, "matrices", "matrices.csv")
    isfile(file) || (say("Sec. 5.4, real matrices: no file $file"); return)
    M = read_rows(file)
    say("Sec. 5.4, real matrices (matrices.jl): rows, columns, nonzeros, blocks, fraction of the rows reached by a block " *
        "in construction (a) (smallest, median, largest over the blocks)")
    for r in M
        say(@sprintf("  %-9s %6d × %5d, nnz %8d, %2d blocks, rows reached %.3f, %.3f, %.3f", r["name"], r["rows"],
                     r["columns"], r["nnz"], r["blocks"], r["frac_min"], r["frac_median"], r["frac_max"]))
    end
    col(f) = [Float64(r[f]) for r in M]
    say(@sprintf("  ranges: rows %d–%d, columns %d–%d; fraction reached, smallest %.3f, largest %.3f, medians %.3f–%.3f",
                 extrema(col("rows"))..., extrema(col("columns"))..., minimum(col("frac_min")), maximum(col("frac_max")),
                 extrema(col("frac_median"))...))
end

function report_cauchy_budget()
    say("Sec. 5.5, Cauchy loss, synthetic n = 2000, c = 1, 300 s per run (task cauchy_budget): status, final G and " *
        "time of each run")
    for (g, rs) in sort(collect(groups("cauchy_budget")); by=first)
        say("  $g: " * join(["k=$(r["k"]) $(r["status"]) G=$(@sprintf("%.3g", r["Gfinal"])) " *
                             "t=$(@sprintf("%.1f", r["elapsed"]))" for r in sort(rs; by=r -> Int(r["k"]))], "; "))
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
    first_session = ("rules", "scales", "competitors", "real", "nonconvex", "columns")
    S1 = merge((groups(t) for t in first_session)...)
    S2 = groups("timing")
    all_tasks = (first_session..., "intro", "cauchy_budget", "real_eps3", "sensitivity", "acceptance", "family2", "fronts",
                 "timing")
    report_provenance(all_tasks)
    report_load()
    report_status(all_tasks)
    report_repetition(S1, S2)
    report_intro()
    report_rules(S1, S2)
    report_block0(S1)
    report_synthetic(S1, S2)
    report_matrices()
    report_real(S1, S2)
    report_cauchy(S1, S2)
    report_cauchy_budget()
    file = joinpath(TABLES, "section5_$(PROTOCOL).txt"); mkpath(TABLES)
    write(file, String(take!(REPORT))); println("wrote ", file)
end
main()
