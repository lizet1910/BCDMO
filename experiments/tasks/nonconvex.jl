# tab:naoconvexo and tab:naoconvexo-tempo: construction (b) (rows of A split between the objectives) on
# the nine real matrices, with the convex loss and with the Cauchy loss (10 points), and the synthetic
# matrix n = 2000, c = 0 with the Cauchy loss (5 points). Blocks (first and second order), block 0 only
# and FS-BB; ε = 1e-2, maxiter = 3e5, max_fevals = 3e6, no time limit.
function nonconvex_tasks(; protocol=default_protocol(), points_real=1:10, points_synthetic=1:5, names=REAL_NAMES,
                         losses=(:power, :cauchy))
    T = NamedTuple[]
    opts = (; protocol, maxiter=300_000, max_fevals=3_000_000)
    variants = [("blocks", :linear), ("blocks", :hess), ("block0", :linear), ("fsbb", :linear)]
    for loss in losses, name in names, (m, model) in variants, k in points_real
        push!(T, mktask("nonconvex|$loss|$name|$model", (kind=:real, name=name, construction=:b, loss=loss, model=model),
                        k, m; opts...))
    end
    if :cauchy in losses
        for (m, model) in variants, k in points_synthetic
            push!(T, mktask("nonconvex|cauchy|synthetic|c=0.0|$model",
                            (kind=:synthetic, n=2000, c=0.0, construction=:b, loss=:cauchy, model=model), k, m; opts...))
        end
    end
    return T
end
tasks() = nonconvex_tasks()
