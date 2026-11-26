# tab:concorrentes and tab:concorrentes-tempo (and the columns n ≥ 1000 of tab:escalas): synthetic
# matrices n ∈ {1000, 2000, 5000}, c ∈ {0, 1}, construction (a); blocks, block 0 only, FS and FS-BB;
# 10 points, ε = 1e-2, maxiter = 2e5 (n = 1000) or 3e5, max_fevals = 5e7, 1200 s per run.
# Supplementary S2.1: block 0 only with ρ = 2 and with σ reset (n ≤ 2000) and, with n = 5000, the reset
# variant (the one with the smallest median of gradients with n = 2000, c = 1).
function competitors_tasks(; protocol=default_protocol(), points=1:10, extras=true)
    T = NamedTuple[]
    for n in (1000, 2000, 5000), c in (0.0, 1.0)
        methods = ["blocks", "block0", "fs", "fsbb"]
        extras && append!(methods, n <= 2000 ? ["block0_rho2", "block0_reset"] : ["block0_reset"])
        for m in methods, k in points
            push!(T, mktask("competitors|n=$n|c=$c", (kind=:synthetic, n=n, c=c, construction=:a), k, m; protocol,
                            maxiter=(n == 1000 ? 200_000 : 300_000), max_fevals=50_000_000, time_limit=1200.0))
        end
    end
    return T
end
tasks() = competitors_tasks()
