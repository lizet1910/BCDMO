# S1.2, choice of ρ in the per-block rule: σ_j ← max(1, σ/√2) ("blocks", the rule of the paper) and
# σ_j ← max(1, σ/2) ("blocks_rho2"). Problems: the four of tab:regras (20 points), the synthetic matrices
# n = 1000, c ∈ {0, 1} (10 points) and ch6-6-b3 and Franz5, construction (a) (10 points).
# ε = 1e-2, maxiter = 3e5, max_fevals = 1e6.
include(joinpath(@__DIR__, "rules.jl"))
function sensitivity_tasks(; protocol=default_protocol())
    T = NamedTuple[]
    opts = (; protocol, maxiter=300_000, max_fevals=1_000_000)
    cases = Any[(p, inst, 1:20) for (p, inst) in RULES_INSTANCES]
    append!(cases, [("n=1000|c=$c", (kind=:synthetic, n=1000, c=c, construction=:a), 1:10) for c in (0.0, 1.0)])
    append!(cases, [(name, (kind=:real, name=name, construction=:a), 1:10) for name in ("ch6-6-b3", "Franz5")])
    for (prefix, inst, points) in cases, m in ("blocks", "blocks_rho2"), k in points
        push!(T, mktask("sensitivity|$prefix", inst, k, m; opts...))
    end
    return T
end
tasks() = sensitivity_tasks()
