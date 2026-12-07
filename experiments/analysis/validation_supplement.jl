# Compare the supplementary tasks, run with protocol :original, with the CSV files of the original code
# (original_results/, commit f57f7eb): Tab. S1 run by run, Fig. S2 run by run, the fronts and metrics of Tab. S2, the
# medians of S1.2, S1.3 and S1.5, the iterations of the timed loops of S1.4, the local indicator of S2.5 and the
# runs of 300 s with the Cauchy-type loss. Counts are compared exactly (gradients with relative tolerance 1e-9);
# values of F, metrics and indicators by their largest relative difference. Times are not compared.
#
# Runs: experiments/run_all.sh 3 (protocol :original). Report:
#   julia --project=experiments experiments/analysis/validation_supplement.jl > experiments/results/validation/sup_report.txt

include(joinpath(@__DIR__, "..", "common.jl"))
const PUB = joinpath(ROOT, "original_results")

pub(f) = read_rows(joinpath(PUB, f * ".csv"))
label(r) = Dict(String(strip(p[1])) => String(strip(p[2]))
                for p in (split(kv, '='; limit=2) for kv in split(string(r["instance"]), ';')) if length(p) == 2)
original(task) = filter(r -> string(r["protocol"]) == "original", task_rows(task))
with_prefix(rs, p) = filter(r -> startswith(string(r["id"]), p), rs)
fval(r) = parse.(Float64, split(string(r["F"])))
nconv(rs) = count(r -> string(r["status"]) == "converged", rs)
medof(rs, f) = median_(Float64.([r[f] for r in rs]))
same_counts(r, it, fe, gr) = Int(r["iter"]) == Int(it) && Int(r["fevals"]) == Int(fe) &&
                             isapprox(Float64(r["grad_evals"]), Float64(gr); rtol=1e-9)
"Largest relative difference between a (new) and b (original), componentwise."
reldiff(a, b) = maximum(abs.(Float64.(a) .- Float64.(b)) ./ max.(abs.(Float64.(b)), 1e-300); init=0.0)
equal(a, b) = reldiff(a, b) <= 1e-9

variant(m, model) = m == "blocks" ? (model == "linear" ? "blocos, 1ª ordem" : "blocos, 2ª ordem") :
                    m == "block0" ? "só bloco 0" : m == "fs" ? "Fliege–Svaiter" : "Fliege–Svaiter BB"

function tab_S1()
    P = Dict((string(p["instancia"]), string(p["variante"]), Int(p["execucao"])) => p for p in pub("tabela5_reais_execucoes"))
    rs = original("real_eps3")
    println("== Tab. S1 (task real_eps3, ε = 1e-3) against tabela5_reais_execucoes.csv: iterations, evaluations of F, gradients")
    perv = Dict{String,Vector{Int}}(); diffs = String[]
    for r in rs
        L = label(r); v = variant(string(r["method"]), get(L, "model", "linear")); key = (L["name"], v, Int(r["k"]))
        s = get!(perv, v, [0, 0]); s[1] += 1
        p = get(P, key, nothing)
        if p === nothing
            push!(diffs, "  missing in original_results: $key"); continue
        end
        if same_counts(r, p["iter"], p["avalF"], p["grad_equiv"])
            s[2] += 1
        else
            push!(diffs, @sprintf("  %-40s iter %7d / %7d  fevals %7d / %7d  grad %9.1f / %9.1f", join(key, " | "),
                                  r["iter"], p["iter"], r["fevals"], p["avalF"], r["grad_evals"], p["grad_equiv"]))
        end
    end
    println(@sprintf("  %d runs (%d in original_results), %d identical", length(rs), length(P), sum(s[2] for s in values(perv); init=0)))
    for (v, s) in sort(collect(perv))
        println(@sprintf("  %-20s %3d runs, %3d identical", v, s...))
    end
    println("  differences (new / original):"); foreach(println, diffs)
end

function fig_S2()
    println("== Fig. S2 (task fronts, S2_r2 and S2_r3) against frente_r2.csv and frente_r3.csv")
    for (case, file, r) in (("S2_r2", "frente_r2", 2), ("S2_r3", "frente_r3", 3))
        P = Dict(Int(p["execucao"]) => p for p in pub(file))
        rs = with_prefix(original("fronts"), "fronts|$case|")
        eq = 0; dF = 0.0
        for x in rs
            p = P[Int(x["k"])]
            eq += same_counts(x, p["iter"], p["avalF"], p["grad_equiv"])
            dF = max(dF, reldiff(fval(x), [p["f$i"] for i in 1:r]))
        end
        println(@sprintf("  %s: %d runs (%d in original_results), %d identical; largest relative difference of F %.2e",
                         case, length(rs), length(P), eq, dF))
    end
end

const FRONT_METHODS = [("blocks", "Algoritmo 1 (blocos)"), ("block0", "só bloco 0"), ("fsbb", "Fliege–Svaiter BB"),
                       ("wsum", "soma ponderada")]

function tab_S2()
    println("== Tab. S2 (task fronts, F1–F6) against metricas_frentes.csv, metricas_frente_FF1.csv and frente_F<c>_<j>.csv")
    println("  case, method: converged, nondominated points, purity, Γ, Δ, hypervolume, total gradients (new / original);")
    println("  largest relative difference of F over the points; identical = all within 1e-9")
    M = Dict((string(p["caso"]), string(p["metodo"])) => p for p in [pub("metricas_frentes"); pub("metricas_frente_FF1")])
    rows = original("fronts")
    for case in ("F1", "F2", "F3", "F4", "F5", "F6")
        groups = [sort(with_prefix(rows, m == "wsum" ? "fronts|$case|wsum|" : "fronts|$case|$m|"); by=r -> Int(r["k"]))
                  for (m, _) in FRONT_METHODS]
        any(isempty, groups) && (println("  $case: no runs"); continue)
        ms = front_metrics([reduce(hcat, fval.(g)) for g in groups])
        for (j, ((_, name), g)) in enumerate(zip(FRONT_METHODS, groups))
            p = M[(case, name)]
            new = [nconv(g), ms[j].points, ms[j].purity, ms[j].Γ, ms[j].Δ, ms[j].hypervolume, sum(Float64(r["grad_evals"]) for r in g)]
            old = [p["convergiram"], p["pontos_nao_dominados"], p["pureza"], p["Gamma"], p["Delta"], p["hipervolume"], p["grad_equiv_total"]]
            Fold = read_rows(joinpath(PUB, "frente_$(case)_$j.csv"))
            dF = maximum((F = fval(r); reldiff(F, [q["f$i"] for i in eachindex(F)])) for (r, q) in zip(g, Fold))
            println(@sprintf("  %s %-22s %3d/%3d  %3d/%3d  %.3f/%.3f  %.3f/%.3f  %.3f/%.3f  %.4f/%.4f  %.1f/%.1f  F %.2e  %s",
                             case, name, new[1], old[1], new[2], old[2], new[3], old[3], new[4], old[4], new[5], old[5],
                             new[6], old[6], new[7], old[7], dF, equal(new, old) && dF <= 1e-9 ? "identical" : "different"))
        end
    end
end

const PROBLEMS = Dict("family1_r2" => "Família 1, r = 2", "family1_r3" => "Família 1, r = 3",
                      "family2_w0" => "Família 2, ω = 0", "family2_w1" => "Família 2, ω = 1",
                      "n=1000|c=0.0" => "n = 1000, c = 0.0", "n=1000|c=1.0" => "n = 1000, c = 1.0",
                      "ch6-6-b3" => "ch6-6-b3", "Franz5" => "Franz5")

"Groups (problem, method) of a task: Dict((prefix, method) => rows)."
function groups_of(task)
    G = Dict{Tuple{String,String},Vector{Dict{String,Any}}}()
    for r in original(task)
        parts = split(string(r["id"]), '|'); m = string(r["method"])
        i = findfirst(==(m), parts)
        push!(get!(G, (join(parts[2:i-1], '|'), m), Dict{String,Any}[]), r)
    end
    return G
end

function sensitivity()
    println("== S1.2 (task sensitivity) against sensibilidade_regra.csv: converged, median iterations, evaluations of F,")
    println("   gradients (new / original)")
    rule = Dict("blocks" => "(iii-b) σ/√2 a cada sucesso", "blocks_rho2" => "(iii) σ/2 a cada sucesso")
    P = Dict((string(p["problema"]), string(p["regra"])) => p for p in pub("sensibilidade_regra"))
    for ((pre, m), rs) in sort(collect(groups_of("sensitivity")); by=first)
        p = P[(PROBLEMS[pre], rule[m])]
        new = [nconv(rs), medof(rs, "iter"), medof(rs, "fevals"), medof(rs, "grad_evals")]
        old = [p["convergiram"], p["iter"], p["avalF"], p["grad_equiv"]]
        println(@sprintf("  %-20s %-12s %2d/%2d  %9.1f/%9.1f  %9.1f/%9.1f  %9.2f/%9.2f  %s", PROBLEMS[pre], m,
                         new[1], old[1], new[2], old[2], new[3], old[3], new[4], old[4],
                         equal(new, old) ? "identical" : @sprintf("largest relative difference %.2e", reldiff(new, old))))
    end
end

function acceptance()
    println("== S1.3 (task acceptance) against testes_aceitacao.csv: converged, median iterations, evaluations of F,")
    println("   doublings, gradients, final σ (new / original)")
    test = Dict("blocks_mixed" => "misto, de [A]", "blocks" => "só com ε (Passo 6)", "blocks_sigma" => "com σ‖s‖²")
    prob = Dict("family1_r2" => "Família 1, r = 2", "family1_r3" => "Família 1, r = 3",
                "family2_w0" => "Família 2, sobrep. 0", "family2_w1" => "Família 2, sobrep. 1")
    P = Dict((string(p["problema"]), string(p["teste"])) => p for p in pub("testes_aceitacao"))
    for ((pre, m), rs) in sort(collect(groups_of("acceptance")); by=first)
        p = P[(prob[pre], test[m])]
        new = [nconv(rs), medof(rs, "iter"), medof(rs, "fevals"), medof(rs, "doublings"), medof(rs, "grad_evals"), medof(rs, "σfinal")]
        old = [p["convergiram"], p["iter"], p["avalF"], p["duplicacoes"], p["grad_equiv"], p["sigma_final"]]
        println(@sprintf("  %-20s %-12s %2d/%2d  %7.1f/%7.1f  %7.1f/%7.1f  %6.1f/%6.1f  %7.2f/%7.2f  %5.0f/%5.0f  %s", prob[pre], m,
                         new[1], old[1], new[2], old[2], new[3], old[3], new[4], old[4], new[5], old[5], new[6], old[6],
                         equal(new, old) ? "identical" : @sprintf("largest relative difference %.2e", reldiff(new, old))))
    end
end

function family2()
    println("== S1.5 (task family2) against estresse_bloco0.csv: converged, Σ block 0 / Σ iterations, median iterations,")
    println("   median steps in block 0 (new / original)")
    P = Dict(Float64(p["omega"]) => p for p in pub("estresse_bloco0"))
    for ((pre, _), rs) in sort(collect(groups_of("family2")); by=x -> parse(Float64, split(x[1][1], '=')[2]))
        ω = parse(Float64, split(pre, '=')[2]); p = P[ω]
        new = [nconv(rs), sum(Float64(r["block0_steps"]) for r in rs) / sum(Float64(r["iter"]) for r in rs),
               medof(rs, "iter"), medof(rs, "block0_steps")]
        old = [p["convergiram"], p["fracao_bloco0"], p["mediana_iter"], p["mediana_passos_bloco0"]]
        println(@sprintf("  ω = %.2f  %2d/%2d  %.6f/%.6f  %7.1f/%7.1f  %5.1f/%5.1f  %s", ω, new[1], old[1], new[2], old[2],
                         new[3], old[3], new[4], old[4], equal(new, old) ? "identical" : @sprintf("largest relative difference %.2e", reldiff(new, old))))
    end
end

function time_profile()
    f = joinpath(RESULTS, "time_profile", "time_profile_original.csv")
    println("== S1.4 (time_profile.jl original) against perfil_tempo.csv: iterations of the timed loops (new / original)")
    isfile(f) || (println("  no file $f"); return)
    method = Dict("blocks" => "Algoritmo 1", "block0" => "só bloco 0", "fsbb" => "Fliege–Svaiter BB")
    P = Dict((string(p["instancia"]), string(p["metodo"]), Int(p["execucao"])) => p for p in pub("perfil_tempo"))
    count_ = Dict("real" => [0, 0], "synthetic" => [0, 0])
    for r in read_rows(f)
        L = label(r); kind = L["kind"]
        inst = kind == "real" ? L["name"] : "sintética, c = 1"
        p = P[(inst, method[string(r["method"])], Int(r["k"]))]
        s = count_[kind]; s[1] += 1; s[2] += Int(r["iter"]) == Int(p["iter"])
        println(@sprintf("  %-18s %-7s %d  %7d/%7d", inst, r["method"], r["k"], r["iter"], p["iter"]))
    end
    for (k, s) in sort(collect(count_))
        println(@sprintf("  %s: %d runs, %d with the same iterations", k, s...))
    end
end

function indicator()
    f = joinpath(RESULTS, "indicator", "indicator_local.csv")
    println("== S2.5 (indicator.jl local, independent of the protocol) against indicador_local.csv: largest relative difference")
    isfile(f) || (println("  no file $f"); return)
    P = Dict(string(p["instancia"]) => p for p in pub("indicador_local"))
    cols = ("global_a", "global_b", "local_a_x0", "local_a_final", "local_b_x0", "local_b_final", "local_cauchy_x0", "local_cauchy_final")
    for r in read_rows(f)
        p = P[r["instance"] == "synthetic" ? "sintetica" : string(r["instance"])]
        println(@sprintf("  %-10s %.2e", r["instance"], reldiff([r[c] for c in cols], [p[c] for c in cols])))
    end
end

function cauchy_budget()
    println("== Cauchy-type loss, synthetic c = 1, 300 s (task cauchy_budget) and nao_convexo_c1_orcamento.csv: status,")
    println("   iterations, final G; the runs stop by time, so their counts depend on the machine")
    for r in sort(original("cauchy_budget"); by=r -> string(r["id"]))
        println(@sprintf("  new       %-48s %-10s iter %8d  G %.3g", r["id"], r["status"], r["iter"], r["Gfinal"]))
    end
    for p in pub("nao_convexo_c1_orcamento")
        println(@sprintf("  original  %-48s %-10s iter %8d  G %.3g", "$(p["metodo"]) | $(p["execucao"])", p["status"], p["iter"], p["G_final"]))
    end
end

function main()
    println("Provenance of the runs with protocol :original (task, runs, provenance without the date)")
    for t in ("real_eps3", "fronts", "sensitivity", "acceptance", "family2", "cauchy_budget")
        rs = original(t)
        prov = unique(first(split(string(r["provenance"]), ";date=")) for r in rs)
        println(@sprintf("  %-14s %5d runs  %s", t, length(rs), isempty(prov) ? "--" : join(prov, " | ")))
    end
    tab_S1(); fig_S2(); tab_S2(); sensitivity(); acceptance(); family2(); time_profile(); indicator(); cauchy_budget()
end
main()
