# Pareto fronts of the supplementary material.
#   Fig. S2 (S3.1): Family 1, r = 2 (construction (a), 100 points, maxiter = 5e5) and r = 3 (construction (b),
#       200 points, maxiter = 2e5); Algorithm 1 only.
#   Tab. S2 (S3.2): fronts F1–F5 with Algorithm 1, block 0 only, FS-BB and the weighted sum (Algorithm 1 with
#       r = 1, per-block rule, k-th weight from the k-th starting point); ε = 1e-2, maxiter = 3e5.
#       F1: Family 1, r = 2, construction (a), 100 weights (t, 1 − t);
#       F2: Family 1, r = 3, construction (b), weights on the grid h = 19 (210);
#       F3: Cauchy loss, synthetic 200 × 50, construction (b), 100 weights;
#       F4, F5: Franz5, construction (b), power and Cauchy losses, 100 weights.
#   Fig. S3 and Tab. S2 (F6): FF1 with n = 1000, ε = 1e-3, maxiter = 3e5, 100 points spread along the
#       Pareto set, the same four methods.
# max_fevals = 1e6 everywhere.
function fronts_tasks(; protocol=default_protocol())
    T = NamedTuple[]
    s50(construction; kw...) = (kind=:synthetic, n=50, c=0.0, construction=construction, kw...)
    for k in 1:100
        push!(T, mktask("fronts|S2_r2", s50(:a), k, "blocks"; protocol, maxiter=500_000, max_fevals=1_000_000))
    end
    for k in 1:200
        push!(T, mktask("fronts|S2_r3", (kind=:family1_r3,), k, "blocks"; protocol, maxiter=200_000, max_fevals=1_000_000))
    end
    cases = [("F1", s50(:a), (r=2, N=100), 1e-2),
             ("F2", (kind=:family1_r3,), (r=3, h=19), 1e-2),
             ("F3", s50(:b; loss=:cauchy), (r=2, N=100), 1e-2),
             ("F4", (kind=:real, name="Franz5", construction=:b), (r=2, N=100), 1e-2),
             ("F5", (kind=:real, name="Franz5", construction=:b, loss=:cauchy), (r=2, N=100), 1e-2),
             ("F6", (kind=:ff1, n=1000, N=100), (r=2, N=100), 1e-3)]
    for (name, inst, w, ε) in cases
        N = w.r == 2 ? w.N : (w.h + 1) * (w.h + 2) ÷ 2
        opts = (; protocol, ε, maxiter=300_000, max_fevals=1_000_000)
        for m in ("blocks", "block0", "fsbb"), k in 1:N
            push!(T, mktask("fronts|$name", inst, k, m; opts...))
        end
        for k in 1:N
            push!(T, mktask("fronts|$name|wsum", (kind=:scalarized, base=inst, w...), k, "blocks"; opts...))
        end
    end
    return T
end
tasks() = fronts_tasks()
