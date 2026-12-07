# Compare the runs of tasks/validation.jl (protocol :original) with the per-run CSV files of the
# manuscript. Integer counts (iterations, evaluations of F) must be equal on the real matrices; on the
# synthetic ones they may vary with the CPU. Gradients: with reuse_gradients = false they are compared
# directly.
#
#   julia --project=experiments experiments/analysis/validation.jl

include(joinpath(@__DIR__, "..", "common.jl"))
const PUB = joinpath(ROOT, "original_results")

parse_label(s) = Dict(split(kv, '=')[1] => split(kv, '=')[2] for kv in split(s, ';'))

const PUB_VARIANT = Dict(
    ("rules", "rule_i") => "(i)", ("rules", "rule_ii") => "(ii)", ("rules", "blocks") => "(iii)", ("rules", "block0") => "só bloco 0",
    ("scales", "blocks") => "regra por bloco", ("scales", "rule_ii") => "regra (ii)", ("scales", "block0") => "só bloco 0",
    ("competitors", "blocks") => "blocos, σ por bloco", ("competitors", "block0") => "só bloco 0, ρ = √2",
    ("competitors", "fs") => "Fliege–Svaiter", ("competitors", "fsbb") => "Fliege–Svaiter BB",
)
function pub_variant(table, method, model)
    haskey(PUB_VARIANT, (table, method)) && return PUB_VARIANT[(table, method)]
    method == "blocks" && return model == "linear" ? "blocos, 1ª ordem" : "blocos, 2ª ordem"
    method == "block0" && return model == "linear" ? "só bloco 0" : "só bloco 0, 2ª ordem"
    return method == "fs" ? "Fliege–Svaiter" : "Fliege–Svaiter BB"
end

# key of an original row and of one of our runs: (file, instance, variant, k)
function pub_rows()
    out = Dict{Any,Dict{String,Any}}()
    for r in read_rows(joinpath(PUB, "tabelas_1_2_execucoes.csv"))
        prob = string(r["problema"]); c = string(r["c"])
        key = r["tabela"] == 1 ? ("rules", prob) : ("scales", prob * "|" * c)
        out[(key..., string(r["variante"]), Int(r["execucao"]))] = r
    end
    for r in read_rows(joinpath(PUB, "tabela2_concorrentes_execucoes.csv"))
        out[("competitors", "n=$(r["n"])|c=$(r["c"])", string(r["variante"]), Int(r["execucao"]))] = r
    end
    for (f, tag) in (("tabela4_reais", "real"), ("construcao_b_reais", "nonconvex_power"), ("nao_convexo_reais", "nonconvex_cauchy"))
        for r in read_rows(joinpath(PUB, f * "_execucoes.csv"))
            out[(tag, string(r["instancia"]), string(r["variante"]), Int(r["execucao"]))] = r
        end
    end
    for r in read_rows(joinpath(PUB, "tabela3_sinteticas_10_execucoes.csv"))
        out[("real", "synthetic|c=$(r["c"])", string(r["variante"]), Int(r["execucao"]))] = r
    end
    return out
end

const RULES_PUB = Dict("family1_r2" => "Família 1, r = 2", "family1_r3" => "Família 1, r = 3",
                       "family2_w0" => "Família 2, ω = 0", "family2_w1" => "Família 2, ω = 1")

function our_key(r)
    parts = split(string(r["id"]), '|')
    table = parts[1]; L = parse_label(string(r["instance"])); model = get(L, "model", "linear")
    m = string(r["method"]); k = Int(r["k"])
    if table == "rules"
        return ("rules", RULES_PUB[parts[2]], pub_variant("rules", m, model), k)
    elseif table == "scales"
        return ("scales", "n = $(L["n"])|$(L["c"])", pub_variant("scales", m, model), k)
    elseif table == "competitors"
        return ("competitors", "n=$(L["n"])|c=$(L["c"])", pub_variant("competitors", m, model), k)
    elseif table == "real"
        inst = L["kind"] == "real" ? L["name"] : "synthetic|c=$(L["c"])"
        return ("real", inst, pub_variant("real", m, model), k)
    else
        return ("nonconvex_" * L["loss"], L["kind"] == "real" ? L["name"] : "synthetic", pub_variant("nonconvex", m, model), k)
    end
end

function main()
    pub = pub_rows()
    ours = task_rows("validation")
    stats = Dict{String,Vector{Int}}()     # group => [n, iter equal, fevals equal, grad equal]
    lines = String[]
    for r in ours
        key = our_key(r)
        g = key[1] * (occursin("synthetic", key[2]) || key[1] in ("rules", "scales", "competitors") ? " (synthetic)" : " (real)")
        s = get!(stats, g, zeros(Int, 4)); s[1] += 1
        if !haskey(pub, key)
            push!(lines, "missing in the manuscript CSV: $key"); continue
        end
        p = pub[key]
        ei = Int(r["iter"]) == Int(p["iter"]); ef = Int(r["fevals"]) == Int(p["avalF"])
        eg = isapprox(Float64(r["grad_evals"]), Float64(p["grad_equiv"]); rtol=1e-9)
        s[2] += ei; s[3] += ef; s[4] += eg
        (ei && ef && eg) || push!(lines, @sprintf("%-70s iter %8d / %8d  fevals %8d / %8d  grad %10.1f / %10.1f",
                                                   join(key, " | "), r["iter"], p["iter"], r["fevals"], p["avalF"],
                                                   r["grad_evals"], p["grad_equiv"]))
    end
    println("group: runs, equal iterations, equal evaluations of F, equal gradients")
    for (g, s) in sort(collect(stats))
        println(rpad(g, 32), join(s, "  "))
    end
    println("\ndifferences:")
    foreach(println, lines)
end
main()
