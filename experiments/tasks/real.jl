# tab:grad and tab:tempo: the nine SuiteSparse matrices (construction (a), 20 points) and the synthetic
# matrix n = 2000, c ∈ {0, 1} (10 points). Blocks with first- and second-order models, block 0 only
# (first order; second order on the real matrices with n ≤ 5000, model :hess_total), FS and FS-BB.
# ε = 1e-2, maxiter = 3e5, max_fevals = 3e6, no time limit.
# With block0_hess = false the second-order block 0 is not run (Tab. S1: ε = 1e-3, real matrices only).
function real_tasks(; protocol=default_protocol(), points_real=1:20, points_synthetic=1:10, names=REAL_NAMES,
                    ε=1e-2, block0_hess=true)
    T = NamedTuple[]
    opts = (; protocol, ε, maxiter=300_000, max_fevals=3_000_000)
    for name in names
        inst(model) = (kind=:real, name=name, construction=:a, model=model)
        variants = [("blocks", :linear), ("blocks", :hess), ("block0", :linear), ("fs", :linear), ("fsbb", :linear)]
        block0_hess && name != "Franz8" && push!(variants, ("block0", :hess_total))          # n = 7176 > 5000
        for (m, model) in variants, k in points_real
            push!(T, mktask("real|$name|$model", inst(model), k, m; opts...))
        end
    end
    for c in (0.0, 1.0)
        inst(model) = (kind=:synthetic, n=2000, c=c, construction=:a, model=model)
        for (m, model) in [("blocks", :linear), ("blocks", :hess), ("block0", :linear), ("fs", :linear), ("fsbb", :linear)],
            k in points_synthetic
            push!(T, mktask("real|synthetic|c=$c|$model", inst(model), k, m; opts...))
        end
    end
    return T
end
tasks() = real_tasks()
